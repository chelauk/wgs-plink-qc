#!/usr/bin/env python3

import argparse
import csv
import math
import json
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("--results", required=True)
parser.add_argument("--require-crate", action="store_true")
args = parser.parse_args()

root = Path(args.results)
failures = []


def check(description, condition):
    status = "PASS" if condition else "FAIL"
    print(f"{status}\t{description}")
    if not condition:
        failures.append(description)


def read_table(path):
    with open(path) as f:
        first = f.readline().rstrip("\r\n")

        if "\t" in first:
            header = [
                x.lstrip("#")
                for x in first.split("\t")
            ]

            for line in f:
                if line.strip():
                    fields = line.rstrip("\r\n").split("\t")

                    if len(fields) != len(header):
                        raise ValueError(
                            f"{path}: unexpected number of columns"
                        )

                    yield dict(zip(header, fields))

        else:
            header = [
                x.lstrip("#")
                for x in first.split()
            ]

            for line in f:
                if line.strip():
                    fields = line.split()

                    if len(fields) != len(header):
                        raise ValueError(
                            f"{path}: unexpected number of columns"
                        )

                    yield dict(zip(header, fields))

# Check conversion outputs.
for chrom in range(1, 23):
    for ext in ("pgen", "pvar", "psam"):
        p = root / "plink" / f"chr{chrom}.{ext}"
        check(
            f"chr{chrom}.{ext}",
            p.is_file() and p.stat().st_size > 0
        )


# Check inventory.
inventory = list(
    read_table(root / "01_inventory/inventory.tsv")
)

check("22 chromosome inventory rows", len(inventory) == 22)

check(
    "100 samples per chromosome",
    all(int(r["samples"]) == 100 for r in inventory)
)

check(
    "44,220 total variant records",
    sum(int(r["records"]) for r in inventory) == 44220
)

check(
    "44,000 biallelic SNP records",
    sum(int(r["biallelic_acgt_snps"])
        for r in inventory) == 44000
)

check(
    "110 multiallelic records",
    sum(int(r["multiallelic_records"])
        for r in inventory) == 110
)


# Check genome-wide sample missingness.
missing = {
    r["IID"]: float(r["F_MISS"])
    for r in read_table(
        root / "08_report/sample_missingness.tsv"
    )
}

check("100 sample missingness records", len(missing) == 100)

check(
    "S0100 elevated missingness",
    0.12 < missing["S0100"] < 0.18
)

check(
    "S0050 partially missing calls converted to missing",
    abs(missing["S0050"] - 22/44220) < 1e-8
)


# Check KING results.
king = list(
    read_table(root / "05_07_structure/king.kin0")
)

check("4,950 KING comparisons", len(king) == 4950)

pairs = {}

for r in king:
    pair = frozenset([r["IID1"], r["IID2"]])
    value = float(r["KINSHIP"])
    pairs[pair] = value

check("4,950 unique KING pairs", len(pairs) == 4950)

check(
    "Finite KING estimates",
    all(math.isfinite(v) for v in pairs.values())
)

for a, b in [
    ("S0001", "S0097"),
    ("S0002", "S0098")
]:
    value = pairs.get(frozenset([a,b]), float("nan"))
    check(
        f"Identical pair {a}/{b}: KING={value}",
        abs(value - 0.5) < 0.01
    )


# Check heterozygosity.
het = {
    r["IID"]: float(r["F"])
    for r in read_table(root / "05_07_structure/het.het")
}

check("100 heterozygosity records", len(het) == 100)

check(
    "S0099 excess heterozygosity",
    het["S0099"] < -0.2
)


# Check PCA.
eigenvalues = [
    float(x)
    for x in (
        root / "05_07_structure/pca.eigenval"
    ).read_text().split()
]

check("20 PCA eigenvalues", len(eigenvalues) == 20)

check(
    "Finite PCA eigenvalues",
    all(math.isfinite(v) for v in eigenvalues)
)

check(
    "100 PCA sample records",
    len(list(read_table(
        root / "05_07_structure/pca.eigenvec"
    ))) == 100
)


# Check RO-Crate.
crate = root / "ro-crate-metadata.json"

if crate.exists():
    with open(crate) as f:
        metadata = json.load(f)

    check(
        "RO-Crate JSON graph present",
        bool(metadata.get("@graph"))
    )

elif args.require_crate:
    check("RO-Crate metadata exists", False)

else:
    print("SKIP\tRO-Crate validation")


print()

if failures:
    print(f"FAILED: {len(failures)} checks")
    raise SystemExit(1)

print("ALL SMOKE TEST CHECKS PASSED")

#!/usr/bin/env python3
"""Regression tests for synthetic WGS sample QC reporting."""

import argparse
import csv
import math
from pathlib import Path


parser = argparse.ArgumentParser()
parser.add_argument("--results", required=True, type=Path)
args = parser.parse_args()

failures = []


def check(condition, description):
    print(
        "PASS" if condition else "FAIL",
        description,
        sep="\t",
    )

    if not condition:
        failures.append(description)


def read_tsv(name):
    with (args.results / name).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


# ---------------------------------------------------------
# 1. Expected output files
# ---------------------------------------------------------

metrics = [
    "f_miss",
    "snp_burden",
    "het_snp_ct",
    "hom_alt_snp_ct",
    "diploid_nonsnp_nonsymbolic_ct",
    "diploid_singleton_ct",
    "titv",
    "panel_het_rate",
    "panel_f",
    "missingness_vs_heterozygosity",
]

expected_files = [
    "master_sample_qc.tsv",
    "sample_qc_summary.tsv",
    "sample_qc_outliers.tsv",
]

expected_files += [
    f"{metric}.{extension}"
    for metric in metrics
    for extension in ("png", "svg")
]

for filename in expected_files:
    path = args.results / filename

    check(
        path.is_file() and path.stat().st_size > 0,
        filename,
    )


# ---------------------------------------------------------
# 2. Master sample table
# ---------------------------------------------------------

rows = read_tsv("master_sample_qc.tsv")

check(len(rows) == 100, "100 sample records")

ids = [row["IID"] for row in rows]

check(len(set(ids)) == 100, "100 unique sample IDs")

check(
    set(ids) == {f"S{i:04d}" for i in range(1, 101)},
    "Expected synthetic sample set",
)

samples = {row["IID"]: row for row in rows}

check(
    all(
        int(row["OBS_CT"]) == 44220
        for row in rows
    ),
    "44,220 genotype observations per sample",
)

check(
    all(
        math.isclose(
            float(row["F_MISS"]),
            int(row["MISSING_CT"]) / int(row["OBS_CT"]),
            rel_tol=1e-10,
            abs_tol=1e-12,
        )
        for row in rows
    ),
    "Missingness fractions consistent with counts",
)


# ---------------------------------------------------------
# 3. Engineered sample abnormalities
# ---------------------------------------------------------

s50 = samples["S0050"]
s99 = samples["S0099"]
s100 = samples["S0100"]

check(
    int(s50["MISSING_CT"]) == 22,
    "S0050: exactly 22 missing genotypes",
)

check(
    s50["FLAG_F_MISS"] == "ZERO_MAD_DEVIATION",
    "S0050: zero-MAD missingness flag",
)

check(
    0.12 <= float(s100["F_MISS"]) <= 0.18,
    "S0100: elevated missingness",
)

check(
    s100["FLAG_F_MISS"] == "ZERO_MAD_DEVIATION",
    "S0100: zero-MAD missingness flag",
)

check(
    s100["FLAG_SNP_BURDEN"] == "LOW",
    "S0100: reduced SNP burden",
)

check(
    float(s99["PANEL_F"]) < -0.2,
    "S0099: excess panel heterozygosity",
)

check(
    s99["FLAG_PANEL_F"] == "LOW",
    "S0099: negative F flag",
)

check(
    s99["FLAG_PANEL_HET_RATE"] == "HIGH",
    "S0099: elevated heterozygosity flag",
)

check(
    s99["FLAG_HET_SNP_CT"] == "HIGH",
    "S0099: elevated heterozygous SNP count",
)

check(
    s99["FLAG_HOM_ALT_SNP_CT"] == "LOW",
    "S0099: reduced homozygous alternate SNP count",
)


# ---------------------------------------------------------
# 4. Identical sample pairs
# ---------------------------------------------------------

for a, b in [
    ("S0001", "S0097"),
    ("S0002", "S0098"),
]:
    check(
        all(
            samples[a][key] == samples[b][key]
            for key in samples[a]
            if key not in ("FID", "IID", "SID")
        ),
        f"{a}/{b}: identical QC metrics",
    )


# ---------------------------------------------------------
# 5. Summary and outlier tables
# ---------------------------------------------------------

summary = read_tsv("sample_qc_summary.tsv")
outliers = read_tsv("sample_qc_outliers.tsv")

check(len(summary) == 9, "Nine evaluated QC metrics")

check(
    all(int(row["n_total"]) == 100 for row in summary),
    "100 sample records per metric",
)

check(
    all(int(row["n_undefined"]) == 0 for row in summary),
    "No undefined synthetic QC metrics",
)

check(
    all(
        row["robust_z"] == "NA"
        for row in outliers
        if row["flag"] == "ZERO_MAD_DEVIATION"
    ),
    "Zero-MAD deviations have undefined robust Z-scores",
)

check(
    all(
        row["IID"] in samples
        and samples[row["IID"]][f'FLAG_{row["metric"]}']
        == row["flag"]
        for row in outliers
    ),
    "Outlier table consistent with master table",
)

check(
    sum(
        int(row["n_high"])
        + int(row["n_low"])
        + int(row["n_zero_mad_deviation"])
        + int(row["n_undefined"])
        for row in summary
    ) == len(outliers),
    "Summary flag counts consistent with outlier table",
)


# ---------------------------------------------------------
# 6. Final result
# ---------------------------------------------------------

if failures:
    print(f"\n{len(failures)} REPORTING CHECKS FAILED")
    raise SystemExit(1)

print("\nALL REPORTING CHECKS PASSED")

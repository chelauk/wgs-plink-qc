#!/usr/bin/env python3
"""Regression tests for genotype concordance reporting."""

import argparse
import csv
import math
import sys
from pathlib import Path

sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[1]
        / "bin/reporting"
    ),
)

from concordance import (
    validate_counts,
    derive_metrics,
    OUTPUT_COLUMNS,
)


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


def read_table(name):
    with (args.results / name).open() as handle:
        return list(
            csv.DictReader(handle, delimiter="\t")
        )


genome = read_table("genome_concordance.tsv")
panel = read_table("panel_concordance.tsv")
chromosomes = read_table("chromosome_concordance.tsv")

expected_pairs = {
    ("S0001", "S0002"),
    ("S0001", "S0050"),
    ("S0001", "S0097"),
    ("S0001", "S0100"),
    ("S0002", "S0098"),
}


def pair_key(row):
    return row["IID1"], row["IID2"]


check(len(genome) == 5, "Five genome-wide comparisons")
check(len(panel) == 5, "Five panel comparisons")
check(len(chromosomes) == 110, "110 chromosome comparisons")

check(
    all(int(row["records"]) == 2010 for row in chromosomes),
    "2,010 records per chromosome comparison",
)

genome_pairs = {pair_key(row): row for row in genome}
panel_pairs = {pair_key(row): row for row in panel}

check(
    set(genome_pairs) == expected_pairs,
    "Expected genome-wide pair set",
)

check(
    set(panel_pairs) == expected_pairs,
    "Expected panel pair set",
)

for label, rows, expected_n in [
    ("genome", genome, 44220),
    ("panel", panel, 43902),
]:

    check(
        all(int(row["records"]) == expected_n for row in rows),
        f"{label}: expected record counts",
    )

    for row in rows:
        obs = int(row["records"])
        joint = int(row["jointly_called"])
        match = int(row["concordant"])
        diff = int(row["discordant"])
        half = int(row["missing_in_one"])
        both = int(row["missing_in_both"])

        pair = pair_key(row)

        check(
            obs == joint + half + both,
            f"{label} {pair}: missingness identity",
        )

        check(
            joint == match + diff,
            f"{label} {pair}: genotype count identity",
        )

        check(
            math.isclose(
                float(row["concordance"]),
                match / joint,
                rel_tol=1e-10,
            ),
            f"{label} {pair}: concordance fraction",
        )


for pair in [
    ("S0001", "S0097"),
    ("S0002", "S0098"),
]:

    for label, rows in [
        ("genome", genome_pairs),
        ("panel", panel_pairs),
    ]:

        row = rows[pair]

        check(
            float(row["concordance"]) == 1
            and int(row["discordant"]) == 0
            and int(row["missing_in_one"]) == 0
            and int(row["missing_in_both"]) == 0,
            f"{label} {pair}: complete genotype identity",
        )


for pair, missing in [
    (("S0001", "S0050"), 22),
    (("S0001", "S0100"), 6611),
]:

    check(
        int(genome_pairs[pair]["missing_in_one"]) == missing,
        f"{pair}: expected genome-wide missingness",
    )


negative = genome_pairs[("S0001", "S0002")]

check(
    0 < float(negative["concordance"]) < 1,
    "Negative control is not identical",
)

check(
    int(negative["ibs0"]) > 0,
    "Negative control has IBS0 genotypes",
)


# Chromosome-level aggregation.

count_fields = [
    "records",
    "jointly_called",
    "concordant",
    "discordant",
    "ibs0",
    "ibs1",
    "missing_in_one",
    "missing_in_both",
]

for pair in expected_pairs:

    rows = [
        row for row in chromosomes
        if pair_key(row) == pair
    ]

    check(
        sorted(int(row["chromosome"]) for row in rows)
        == list(range(1, 23)),
        f"{pair}: exactly 22 autosomes",
    )

    check(
        all(
            sum(int(row[field]) for row in rows)
            == int(genome_pairs[pair][field])
            for field in count_fields
        ),
        f"{pair}: chromosome counts reconcile",
    )


# Mathematical edge cases using constructed count vectors.

both_missing = {
    "OBS_CT": 10,
    "IBS_OBS_CT": 7,
    "IBS0_CT": 1,
    "IBS1_CT": 2,
    "IBS2_CT": 4,
    "HALFMISS_CT": 1,
    "DIFF_CT": 4,
}

validate_counts(both_missing, 10)

row = dict(zip(
    OUTPUT_COLUMNS,
    derive_metrics(("A", "B"), both_missing),
))

check(
    row["missing_in_both"] == 2,
    "Edge case: both samples missing",
)

check(
    math.isclose(row["concordance"], 4 / 7),
    "Edge case: missing calls excluded from concordance",
)


all_missing = {
    "OBS_CT": 10,
    "IBS_OBS_CT": 0,
    "IBS0_CT": 0,
    "IBS1_CT": 0,
    "IBS2_CT": 0,
    "HALFMISS_CT": 0,
    "DIFF_CT": 0,
}

validate_counts(all_missing, 10)

row = dict(zip(
    OUTPUT_COLUMNS,
    derive_metrics(("A", "B"), all_missing),
))

check(
    row["concordance"] == "NA",
    "Edge case: undefined concordance with no joint calls",
)

check(
    row["missing_in_both"] == 10,
    "Edge case: all genotypes missing",
)


invalid = dict(both_missing)
invalid["DIFF_CT"] += 1

try:
    validate_counts(invalid, 10)
except ValueError:
    rejected = True
else:
    rejected = False

check(
    rejected,
    "Edge case: inconsistent discordance counts rejected",
)


if failures:
    print(f"\n{len(failures)} CONCORDANCE CHECKS FAILED")
    raise SystemExit(1)

print("\nALL CONCORDANCE CHECKS PASSED")

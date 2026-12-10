#!/usr/bin/env python3
"""Regression tests for integrated synthetic sample QC."""

import argparse
import csv
import math
from collections import Counter
from pathlib import Path


parser = argparse.ArgumentParser()
parser.add_argument("--results", required=True, type=Path)
parser.add_argument(
    "--candidate-only",
    action="store_true",
    help="Validate integrated results without synthetic control pairs",
)

args = parser.parse_args()

failures = []
checks = 0


def check(condition, description):
    global checks
    checks += 1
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


def close(a, b):
    return math.isclose(
        float(a), float(b),
        rel_tol=1e-8,
        abs_tol=1e-10,
    )


def missing(value):
    return value in ("NA", "", ".", "NaN", "nan")


# 1. Expected output files

tables = [
    "integrated_sample_qc.tsv",
    "sample_review_candidates.tsv",
    "integrated_qc_summary.tsv",
    "qc_pearson_correlations.tsv",
    "qc_spearman_correlations.tsv",
]

figures = [
    "qc_pearson_heatmap",
    "qc_spearman_heatmap",
    "heterozygosity_kinship_connectivity",
    "missingness_vs_pca_contribution",
]

for filename in tables + [
    f"{figure}.{extension}"
    for figure in figures
    for extension in ("png", "svg")
]:
    path = args.results / filename

    check(
        path.is_file() and path.stat().st_size > 0,
        filename,
    )


# 2. Sample identity and dimensions

master = read_table("integrated_sample_qc.tsv")
review = read_table("sample_review_candidates.tsv")

summary = {
    row["metric"]: int(row["value"])
    for row in read_table("integrated_qc_summary.tsv")
}

expected_samples = {
    f"S{i:04d}" for i in range(1, 101)
}

indexed = {
    row["IID"]: row for row in master
}

check(len(master) == 100, "100 integrated sample records")

check(
    len(master[0]) == 124,
    "124 integrated columns",
)

check(
    set(indexed) == expected_samples,
    "Expected complete sample set",
)

check(
    len(indexed) == len(master),
    "Unique integrated sample identifiers",
)

check(
    summary["sample_records"] == len(master),
    "Summary sample count reconciles",
)

check(
    summary["integrated_columns"] == len(master[0]),
    "Summary column count reconciles",
)


# 3. Review indicators

expected_flags = {
    "REVIEW_SAMPLE_QC": 5,
    "REVIEW_REPEAT_CANDIDATE": 4,
    "REVIEW_UNDEFINED_METRICS": 0,
    "REVIEW_KINSHIP_MEDIAN_HIGH": 1,
    "REVIEW_CONNECTIVITY_HIGH": 0,
    "REVIEW_CONNECTIVITY_ZERO_MAD": 5,
    "REVIEW_PCA_CONTRIBUTION_HIGH": 5,
}

for flag, expected in expected_flags.items():

    values = [int(row[flag]) for row in master]

    check(
        all(value in (0, 1) for value in values),
        f"{flag}: binary indicators",
    )

    check(
        sum(values) == expected,
        f"{flag}: expected synthetic count",
    )

    check(
        summary[flag] == sum(values),
        f"{flag}: summary reconciles",
    )

check(
    all(
        int(row["N_REVIEW_INDICATORS"])
        == sum(int(row[f]) for f in expected_flags)
        for row in master
    ),
    "Per-sample review indicator totals reconcile",
)

expected_review = {
    "S0001", "S0002", "S0012", "S0050", "S0059",
    "S0077", "S0097", "S0098", "S0099", "S0100",
}

observed_review = {
    row["IID"]
    for row in master
    if int(row["N_REVIEW_INDICATORS"]) > 0
}

check(
    observed_review == expected_review,
    "Expected synthetic review sample set",
)

check(
    len(review) == len(expected_review),
    "Expected review table dimensions",
)

check(
    {row["IID"] for row in review} == observed_review,
    "Review table matches integrated table",
)

check(
    summary["samples_with_review_indicators"]
    == len(observed_review),
    "Reviewed sample count reconciles",
)

check(
    summary["samples_without_review_indicators"]
    == len(master) - len(observed_review),
    "Unreviewed sample count reconciles",
)


# 4. Engineered abnormalities

repeat_members = {
    "S0001", "S0002", "S0097", "S0098"
}

engineered = repeat_members | {
    "S0050", "S0099", "S0100"
}

check(
    engineered <= observed_review,
    "All engineered sample records recovered",
)

for iid in sorted(repeat_members):

    row = indexed[iid]

    check(
        int(row["N_REPEAT_CANDIDATES"]) == 1,
        f"{iid}: one repeat candidate",
    )

    check(
        int(row["N_REPEAT_PAIRS_TESTED"]) == 1,
        f"{iid}: candidate pair tested",
    )

    check(
        row["REPEAT_CONCORDANCE_STATUS"] == "COMPLETE",
        f"{iid}: complete concordance status",
    )

    for field in [
        "REPEAT_GENOME_MIN_CONCORDANCE",
        "REPEAT_PANEL_MIN_CONCORDANCE",
        "REPEAT_GENOME_MIN_JOINT_CALL_RATE",
    ]:

        check(
            close(row[field], 1),
            f"{iid}: {field} equals one",
        )

    check(
        close(row["REPEAT_GENOME_MAX_DISCORDANT"], 0),
        f"{iid}: zero discordant genotypes",
    )

    check(
        int(row["REVIEW_PCA_CONTRIBUTION_HIGH"]) == 1,
        f"{iid}: high PCA contribution detected",
    )


# 5. Samples without repeat candidates

others = [
    row for row in master
    if row["IID"] not in repeat_members
]

check(
    len(others) == 96,
    "96 non-repeat sample records",
)

check(
    all(
        row["REPEAT_CONCORDANCE_STATUS"]
        == "NO_REPEAT_CANDIDATES"
        for row in others
    ),
    "Correct status for non-repeat samples",
)

check(
    all(
        int(row["N_REPEAT_CANDIDATES"]) == 0
        and int(row["N_REPEAT_PAIRS_TESTED"]) == 0
        for row in others
    ),
    "No repeat comparisons assigned to other samples",
)

for field in [
    "REPEAT_GENOME_MIN_CONCORDANCE",
    "REPEAT_PANEL_MIN_CONCORDANCE",
    "REPEAT_GENOME_MIN_JOINT_CALL_RATE",
    "REPEAT_GENOME_MAX_DISCORDANT",
]:

    check(
        all(missing(row[field]) for row in others),
        f"{field}: NA for non-repeat samples",
    )

check(
    summary["repeat_candidate_pairs"] == 2,
    "Two repeat candidate pairs",
)

check(
    summary["repeat_pairs_tested_both_datasets"] == 2,
    "Two fully tested repeat candidate pairs",
)

check(
    summary["noncandidate_genome_comparisons"] == (0 if args.candidate_only else 3),
    "Expected noncandidate genome control count",
)

check(
    summary["noncandidate_panel_comparisons"] == (0 if args.candidate_only else 3),
    "Expected noncandidate panel control count",
)

check(
    sum(int(row["N_REPEAT_CANDIDATES"]) for row in master)
    == 2 * summary["repeat_candidate_pairs"],
    "Repeat candidate degrees reconcile",
)


# 6. Excess heterozygosity and missingness

excess = indexed["S0099"]

check(
    float(excess["PANEL_HET_RATE"]) > 0.8,
    "S0099: extreme heterozygosity",
)

check(
    float(excess["PANEL_F"]) < -1,
    "S0099: strongly negative panel F",
)

check(
    int(excess["N_GE_THIRD"]) == 99,
    "S0099: 99 candidate relationships",
)

check(
    int(excess["REVIEW_KINSHIP_MEDIAN_HIGH"]) == 1,
    "S0099: elevated median kinship flagged",
)

check(
    int(excess["REVIEW_CONNECTIVITY_ZERO_MAD"]) == 1,
    "S0099: zero-MAD connectivity flagged",
)

check(
    int(excess["N_REPEAT_CANDIDATES"]) == 0,
    "S0099: not classified as repeat candidate",
)

for iid, expected_missing in [
    ("S0050", 22),
    ("S0100", 6611),
]:

    row = indexed[iid]

    check(
        int(row["MISSING_CT"]) == expected_missing,
        f"{iid}: expected missing genotype count",
    )

    check(
        close(
            row["F_MISS"],
            expected_missing / 44220,
        ),
        f"{iid}: missingness fraction reconciles",
    )

    check(
        int(row["REVIEW_SAMPLE_QC"]) == 1,
        f"{iid}: sample QC review indicator",
    )


# 7. Zero-MAD connectivity handling

check(
    all(
        missing(row["RZ_N_GE_THIRD"])
        for row in master
    ),
    "Zero-MAD connectivity Z-scores remain undefined",
)

check(
    all(
        int(row["REVIEW_CONNECTIVITY_ZERO_MAD"])
        == int(int(row["N_GE_THIRD"]) > 1)
        for row in master
    ),
    "Zero-MAD connectivity indicators reconcile",
)


# 8. PCA contribution metrics

pcs = [f"PC{k}" for k in range(1, 21)]

for pc in pcs:

    check(
        close(
            sum(
                float(row[f"{pc}_CONTRIBUTION"])
                for row in master
            ),
            1,
        ),
        f"{pc}: integrated contributions sum to one",
    )

check(
    all(
        close(
            row["MAX_PC_CONTRIBUTION"],
            max(
                float(row[f"{pc}_CONTRIBUTION"])
                for pc in pcs
            ),
        )
        for row in master
    ),
    "Maximum PCA contributions reconcile",
)

check(
    all(
        row["MAX_PC_CONTRIBUTION_COMPONENT"] in pcs
        and close(
            row["MAX_PC_CONTRIBUTION"],
            row[
                row["MAX_PC_CONTRIBUTION_COMPONENT"]
                + "_CONTRIBUTION"
            ],
        )
        for row in master
    ),
    "Maximum contribution component labels reconcile",
)


# 9. Correlation matrix validation

for method in ("pearson", "spearman"):

    rows = read_table(
        f"qc_{method}_correlations.tsv"
    )

    metrics = [row["metric"] for row in rows]

    matrix = {
        row["metric"]: row for row in rows
    }

    check(
        len(metrics) == 16,
        f"{method}: 16 correlation metrics",
    )

    check(
        len(set(metrics)) == len(metrics),
        f"{method}: unique correlation metrics",
    )

    check(
        all(
            set(row) == {"metric", *metrics}
            for row in rows
        ),
        f"{method}: square correlation matrix",
    )

    check(
        all(
            missing(matrix[a][b])
            or (
                math.isfinite(float(matrix[a][b]))
                and abs(float(matrix[a][b])) <= 1 + 1e-10
            )
            for a in metrics
            for b in metrics
        ),
        f"{method}: valid correlation values",
    )

    check(
        all(
            (
                missing(matrix[a][b])
                and missing(matrix[b][a])
            )
            or (
                not missing(matrix[a][b])
                and not missing(matrix[b][a])
                and close(matrix[a][b], matrix[b][a])
            )
            for a in metrics
            for b in metrics
        ),
        f"{method}: symmetric correlation matrix",
    )

    check(
        all(
            missing(matrix[a][a])
            or close(matrix[a][a], 1)
            for a in metrics
        ),
        f"{method}: valid diagonal entries",
    )

    check(
        missing(matrix["DIPLOID_SINGLETON_CT"]
                      ["DIPLOID_SINGLETON_CT"]),
        f"{method}: constant singleton metric undefined",
    )


# 10. Final result

print(f"\nTotal checks: {checks}")
print(f"Passed: {checks - len(failures)}")
print(f"Failed: {len(failures)}")

if failures:
    raise SystemExit(1)

print("\nALL INTEGRATED QC CHECKS PASSED")

#!/usr/bin/env python3
"""Regression tests for synthetic PCA reporting."""

import argparse
import csv
import math
from pathlib import Path


parser = argparse.ArgumentParser()
parser.add_argument("--results", required=True, type=Path)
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


def close(a, b, tol=1e-8):
    return math.isclose(
        a, b,
        rel_tol=tol,
        abs_tol=tol,
    )


PCS = [f"PC{k}" for k in range(1, 21)]

EXPECTED_SAMPLES = {
    f"S{i:04d}" for i in range(1, 101)
}

REPEAT_MEMBERS = {
    "S0001",
    "S0002",
    "S0097",
    "S0098",
}

EXPECTED_REPEATS = {
    ("S0001", "S0097"),
    ("S0002", "S0098"),
}


# ---------------------------------------------------------
# 1. Expected reporting files
# ---------------------------------------------------------

tables = [
    "pca_eigenvalues.tsv",
    "pca_scores.tsv",
    "pca_sample_contributions.tsv",
    "pca_component_summary.tsv",
    "pca_qc_correlations.tsv",
    "pca_repeat_distances.tsv",
    "pca_validation.tsv",
]

figures = [
    "pca_scree",
    "pca_pc1_pc2",
    "pca_pc3_pc4",
    "pca_pc5_pc6",
    "pca_component_concentration",
    "pca_effective_contributors",
    "pca_qc_pearson_heatmap",
    "pca_qc_spearman_heatmap",
]

expected_files = tables + [
    f"{figure}.{extension}"
    for figure in figures
    for extension in ("png", "svg")
]

for filename in expected_files:

    path = args.results / filename

    check(
        path.is_file() and path.stat().st_size > 0,
        filename,
    )


# ---------------------------------------------------------
# 2. Load reporting tables
# ---------------------------------------------------------

eigenvalues = read_table("pca_eigenvalues.tsv")
scores = read_table("pca_scores.tsv")
contributions = read_table("pca_sample_contributions.tsv")
components = read_table("pca_component_summary.tsv")
correlations = read_table("pca_qc_correlations.tsv")
repeats = read_table("pca_repeat_distances.tsv")

validation = {
    row["metric"]: float(row["value"])
    for row in read_table("pca_validation.tsv")
}

check(len(eigenvalues) == 20, "20 eigenvalues")
check(len(scores) == 100, "100 PCA sample records")
check(len(contributions) == 100, "100 contribution records")
check(len(components) == 20, "20 component summaries")
check(len(correlations) == 280, "280 PCA-QC correlations")
check(len(repeats) == 2, "Two repeat-pair distances")

check(
    {row["IID"] for row in scores} == EXPECTED_SAMPLES,
    "Expected PCA sample set",
)

check(
    {row["IID"] for row in contributions} == EXPECTED_SAMPLES,
    "Expected contribution sample set",
)

check(
    len({row["IID"] for row in scores}) == len(scores),
    "Unique PCA sample identifiers",
)

check(
    len({row["IID"] for row in contributions})
    == len(contributions),
    "Unique contribution sample identifiers",
)


# ---------------------------------------------------------
# 3. Eigenvalue validation
# ---------------------------------------------------------

check(
    [row["PC"] for row in eigenvalues] == PCS,
    "Expected eigenvalue component order",
)

values = [
    float(row["eigenvalue"])
    for row in eigenvalues
]

check(
    all(math.isfinite(v) and v > 0 for v in values),
    "Finite positive eigenvalues",
)

check(
    all(a >= b for a, b in zip(values, values[1:])),
    "Descending eigenvalues",
)

check(
    close(values[0], 1.97769, tol=1e-5),
    "Expected PC1 eigenvalue",
)

check(
    close(values[1], 1.95394, tol=1e-5),
    "Expected PC2 eigenvalue",
)

check(
    close(values[2], 1.09479, tol=1e-5),
    "Expected PC3 eigenvalue",
)

check(
    close(
        sum(
            float(row["retained_eigenvalue_fraction"])
            for row in eigenvalues
        ),
        1,
    ),
    "Retained eigenvalue fractions sum to one",
)

check(
    close(
        float(eigenvalues[-1]["cumulative_retained_fraction"]),
        1,
    ),
    "Final cumulative retained fraction equals one",
)


# ---------------------------------------------------------
# 4. Independent orthonormality validation
# ---------------------------------------------------------

max_deviation = 0.0

for i, pc1 in enumerate(PCS):

    for j, pc2 in enumerate(PCS):

        product = sum(
            float(row[pc1]) * float(row[pc2])
            for row in scores
        )

        expected = 1.0 if i == j else 0.0

        max_deviation = max(
            max_deviation,
            abs(product - expected),
        )

check(
    max_deviation <= 1e-4,
    "Independent orthonormality validation",
)

check(
    close(
        max_deviation,
        validation["max_orthonormality_deviation"],
        tol=1e-10,
    ),
    "Reported orthonormality deviation reconciles",
)

check(
    validation["sample_records"] == 100,
    "Validation summary sample count",
)

check(
    validation["principal_components"] == 20,
    "Validation summary PC count",
)


# ---------------------------------------------------------
# 5. Sample contributions and component summaries
# ---------------------------------------------------------

component_index = {
    row["PC"]: row for row in components
}

score_index = {
    row["IID"]: row for row in scores
}

check(
    set(component_index) == set(PCS),
    "Expected component summary set",
)

for pc in PCS:

    observed = [
        float(row[pc])
        for row in contributions
    ]

    check(
        all(math.isfinite(v) and 0 <= v <= 1 for v in observed),
        f"{pc}: valid sample contributions",
    )

    check(
        close(sum(observed), 1),
        f"{pc}: contributions sum to one",
    )

    norm = sum(
        float(row[pc]) ** 2
        for row in scores
    )

    check(
        all(
            close(
                float(row[pc]),
                float(score_index[row["IID"]][pc]) ** 2 / norm,
            )
            for row in contributions
        ),
        f"{pc}: contributions reconcile with coordinates",
    )

    ranked = sorted(observed, reverse=True)

    component = component_index[pc]

    effective_n = 1 / sum(v ** 2 for v in observed)

    check(
        close(
            effective_n,
            float(component["effective_contributing_samples"]),
        ),
        f"{pc}: effective contributor count reconciles",
    )

    check(
        1 <= effective_n <= 100,
        f"{pc}: effective contributor count within bounds",
    )

    check(
        close(
            ranked[0],
            float(component["max_sample_contribution"]),
        ),
        f"{pc}: maximum contribution reconciles",
    )

    check(
        close(
            sum(ranked[:4]),
            float(component["top4_contribution"]),
        ),
        f"{pc}: top-four contributions reconcile",
    )

    check(
        close(
            sum(ranked[:10]),
            float(component["top10_contribution"]),
        ),
        f"{pc}: top-ten contributions reconcile",
    )

    repeat_fraction = sum(
        float(row[pc])
        for row in contributions
        if row["IID"] in REPEAT_MEMBERS
    )

    check(
        close(
            repeat_fraction,
            float(component["repeat_candidate_contribution"]),
        ),
        f"{pc}: repeat-member contribution reconciles",
    )


# ---------------------------------------------------------
# 6. Expected synthetic PCA structure
# ---------------------------------------------------------

pc1 = component_index["PC1"]
pc2 = component_index["PC2"]

check(
    close(
        float(pc1["repeat_candidate_contribution"]),
        0.9956488245,
        tol=1e-5,
    ),
    "PC1 dominated by repeat genomes",
)

check(
    close(
        float(pc2["repeat_candidate_contribution"]),
        0.9562491653,
        tol=1e-5,
    ),
    "PC2 dominated by repeat genomes",
)

check(
    4 <= float(pc1["effective_contributing_samples"]) < 4.1,
    "PC1 effective contributor count near four",
)

check(
    4 <= float(pc2["effective_contributing_samples"]) < 4.5,
    "PC2 effective contributor count near four",
)

check(
    all(
        float(component_index[pc]["repeat_candidate_contribution"])
        < 0.001
        for pc in PCS[2:]
    ),
    "Minimal repeat contributions to PC3-PC20",
)

check(
    all(
        float(component_index[pc]["effective_contributing_samples"])
        > 20
        for pc in PCS[2:]
    ),
    "Broader contributions to PC3-PC20",
)


# ---------------------------------------------------------
# 7. Repeat-pair distances
# ---------------------------------------------------------

observed_repeats = {
    tuple(sorted([row["IID1"], row["IID2"]]))
    for row in repeats
}

check(
    observed_repeats == EXPECTED_REPEATS,
    "Expected engineered repeat pairs",
)

for row in repeats:

    a = row["IID1"]
    b = row["IID2"]

    differences = [
        float(score_index[a][pc])
        - float(score_index[b][pc])
        for pc in PCS
    ]

    distance = math.sqrt(
        sum(v ** 2 for v in differences)
    )

    check(
        close(
            distance,
            float(row["distance_all_retained_PCs"]),
        ),
        f"{a}/{b}: PCA distance reconciles",
    )

    check(
        distance <= 1e-8,
        f"{a}/{b}: identical retained PCA coordinates",
    )

    check(
        float(row["distance_PC1_PC2"]) <= 1e-8,
        f"{a}/{b}: identical PC1-PC2 coordinates",
    )


# ---------------------------------------------------------
# 8. PCA-QC correlations
# ---------------------------------------------------------

metrics = [
    "F_MISS",
    "PANEL_HET_RATE",
    "PANEL_F",
    "KINSHIP_MEDIAN",
    "KINSHIP_MAX",
    "N_GE_THIRD",
    "RELATED_FRACTION",
]

expected_keys = {
    (pc, metric, method)
    for pc in PCS
    for metric in metrics
    for method in ("pearson", "spearman")
}

observed_keys = {
    (row["PC"], row["metric"], row["method"])
    for row in correlations
}

check(
    observed_keys == expected_keys,
    "Complete PCA-QC correlation combinations",
)

check(
    len(observed_keys) == len(correlations),
    "Unique correlation combinations",
)

check(
    all(int(row["n"]) == 100 for row in correlations),
    "100 samples per synthetic correlation",
)

check(
    all(
        row["correlation"] != "NA"
        and math.isfinite(float(row["correlation"]))
        and abs(float(row["correlation"])) <= 1 + 1e-10
        for row in correlations
    ),
    "Finite synthetic correlations within valid bounds",
)


# ---------------------------------------------------------
# 9. Final result
# ---------------------------------------------------------

print(f"\nTotal checks: {checks}")
print(f"Passed: {checks - len(failures)}")
print(f"Failed: {len(failures)}")

if failures:
    raise SystemExit(1)

print("\nALL POPULATION STRUCTURE CHECKS PASSED")

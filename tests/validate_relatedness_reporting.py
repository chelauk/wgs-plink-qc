#!/usr/bin/env python3
"""Regression tests for synthetic KING relatedness reporting."""

import argparse
import csv
import math
from collections import Counter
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
# 1. Expected reporting outputs
# ---------------------------------------------------------

tables = [
    "relatedness_summary.tsv",
    "relationship_classes.tsv",
    "related_pairs.tsv",
    "repeat_candidates.tsv",
    "sample_relatedness.tsv",
    "network_summary.tsv",
    "relationship_components.tsv",
    "relationship_component_members.tsv",
]

figures = [
    "kinship_distribution",
    "kinship_vs_ibs0",
    "relationship_degree",
    "heterozygosity_vs_degree",
    "panel_f_vs_median_kinship",
    "missingness_vs_degree",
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
# 2. Overall pairwise statistics
# ---------------------------------------------------------

summary = {
    row["metric"]: float(row["value"])
    for row in read_tsv("relatedness_summary.tsv")
}

expected_summary = {
    "sample_records": 100,
    "panel_markers": 43902,
    "expected_pairs": 4950,
    "observed_pairs": 4950,
    "kinship_max": 0.5,
    "pairs_ge_repeat": 2,
    "pairs_ge_first": 2,
    "pairs_ge_second": 2,
    "pairs_ge_third": 101,
}

for metric, value in expected_summary.items():
    check(
        summary[metric] == value,
        f"{metric}: {value}",
    )

check(
    all(math.isfinite(x) for x in summary.values()),
    "Finite summary statistics",
)


# ---------------------------------------------------------
# 3. Mutually exclusive relationship classes
# ---------------------------------------------------------

classes = {
    row["relationship_class"]: int(row["pairs"])
    for row in read_tsv("relationship_classes.tsv")
}

expected_classes = {
    "repeat": 2,
    "first": 0,
    "second": 0,
    "third": 99,
    "below_third": 4849,
}

check(
    classes == expected_classes,
    "Expected relationship class counts",
)

check(
    sum(classes.values()) == 4950,
    "Relationship classes reconcile with total pairs",
)


# ---------------------------------------------------------
# 4. Engineered repeat pairs
# ---------------------------------------------------------

repeats = read_tsv("repeat_candidates.tsv")

expected_repeats = {
    ("S0001", "S0097"),
    ("S0002", "S0098"),
}

observed_repeats = {
    tuple(sorted([row["IID1"], row["IID2"]]))
    for row in repeats
}

check(
    len(repeats) == 2,
    "Exactly two repeat candidate records",
)

check(
    observed_repeats == expected_repeats,
    "Both engineered repeat pairs detected",
)

check(
    all(float(row["KINSHIP"]) == 0.5 for row in repeats),
    "Repeat candidates have KING=0.5",
)

check(
    all(int(row["IBS0"]) == 0 for row in repeats),
    "Repeat candidates have IBS0=0",
)

check(
    all(int(row["NSNP"]) == 43902 for row in repeats),
    "Repeat candidates share all panel observations",
)

check(
    all(
        float(row["JOINT_CALL_RATE"]) == 1
        for row in repeats
    ),
    "Repeat candidates have complete joint calls",
)


# ---------------------------------------------------------
# 5. Spurious relatedness associated with S0099
# ---------------------------------------------------------

related = read_tsv("related_pairs.tsv")

check(
    len(related) == 101,
    "101 candidate related pairs",
)

pair_keys = [
    tuple(sorted([row["IID1"], row["IID2"]]))
    for row in related
]

check(
    len(set(pair_keys)) == len(pair_keys),
    "Unique candidate related pairs",
)

check(
    all(a != b for a, b in pair_keys),
    "No candidate self-comparisons",
)

third = [
    row for row in related
    if row["RELATIONSHIP_CLASS"] == "third"
]

check(
    len(third) == 99,
    "99 third-degree candidate pairs",
)

check(
    all(
        "S0099" in (row["IID1"], row["IID2"])
        for row in third
    ),
    "All third-degree candidates involve S0099",
)

check(
    {
        sample
        for row in third
        for sample in (row["IID1"], row["IID2"])
        if sample != "S0099"
    } == {
        f"S{i:04d}"
        for i in range(1, 101)
        if i != 99
    },
    "S0099 connected to every other sample",
)

check(
    all(
        math.isclose(
            float(row["IBS0_RATE"]),
            int(row["IBS0"]) / int(row["NSNP"]),
            rel_tol=1e-10,
            abs_tol=1e-12,
        )
        for row in related
    ),
    "IBS0 fractions consistent with counts",
)


# ---------------------------------------------------------
# 6. Sample-level connectivity
# ---------------------------------------------------------

sample_rows = read_tsv("sample_relatedness.tsv")
samples = {row["IID"]: row for row in sample_rows}

check(
    len(sample_rows) == len(samples) == 100,
    "100 unique sample relatedness records",
)

check(
    set(samples) == {f"S{i:04d}" for i in range(1, 101)},
    "Expected synthetic sample identifiers",
)

check(
    all(int(row["N_PAIRS"]) == 99 for row in sample_rows),
    "99 comparisons per sample",
)

check(
    int(samples["S0099"]["N_GE_THIRD"]) == 99,
    "S0099: 99 candidate relatives",
)

check(
    float(samples["S0099"]["RELATED_FRACTION"]) == 1,
    "S0099: complete candidate connectivity",
)

check(
    int(samples["S0099"]["N_GE_SECOND"]) == 0,
    "S0099: no second-degree or closer candidates",
)

check(
    0.0442 <= float(samples["S0099"]["KINSHIP_MEDIAN"])
    < 0.0884,
    "S0099: elevated median kinship",
)

check(
    float(samples["S0099"]["PANEL_F"]) < -0.2,
    "S0099: excess heterozygosity retained",
)

degrees = Counter(
    int(row["N_GE_THIRD"])
    for row in sample_rows
)

check(
    degrees == {1: 95, 2: 4, 99: 1},
    "Expected sample degree distribution",
)

for level, pairs in [
    ("REPEAT", 2),
    ("FIRST", 2),
    ("SECOND", 2),
    ("THIRD", 101),
]:
    check(
        sum(
            int(row[f"N_GE_{level}"])
            for row in sample_rows
        ) == 2 * pairs,
        f"{level}: sample degrees reconcile with edges",
    )


# ---------------------------------------------------------
# 7. Relationship network structure
# ---------------------------------------------------------

networks = {
    row["network"]: row
    for row in read_tsv("network_summary.tsv")
}

expected_networks = {
    "repeat": (2, 98, 2, 96, 4, 2),
    "first": (2, 98, 2, 96, 4, 2),
    "second": (2, 98, 2, 96, 4, 2),
    "third": (101, 1, 1, 0, 100, 100),
}

network_fields = [
    "edges",
    "components_including_isolates",
    "nontrivial_components",
    "isolated_samples",
    "connected_samples",
    "largest_component",
]

for network, expected in expected_networks.items():
    observed = tuple(
        int(networks[network][field])
        for field in network_fields
    )

    check(
        observed == expected,
        f"{network}: expected network topology",
    )


# ---------------------------------------------------------
# 8. Component membership consistency
# ---------------------------------------------------------

components = read_tsv("relationship_components.tsv")
members = read_tsv("relationship_component_members.tsv")

check(
    len(components) == 295,
    "295 components across four networks",
)

check(
    len(members) == 400,
    "400 component membership records",
)

for network in expected_networks:

    net_components = [
        row for row in components
        if row["network"] == network
    ]

    net_members = [
        row for row in members
        if row["network"] == network
    ]

    check(
        len(net_members) == 100
        and {row["IID"] for row in net_members} == set(samples),
        f"{network}: complete sample membership",
    )

    membership_counts = Counter(
        row["component_id"]
        for row in net_members
    )

    component_sizes = {
        row["component_id"]: int(row["sample_records"])
        for row in net_components
    }

    check(
        membership_counts == component_sizes,
        f"{network}: component sizes reconcile",
    )

    check(
        sum(int(row["edges"]) for row in net_components)
        == int(networks[network]["edges"]),
        f"{network}: component edges reconcile",
    )


# ---------------------------------------------------------
# 9. Final result
# ---------------------------------------------------------

if failures:
    print(f"\n{len(failures)} RELATEDNESS CHECKS FAILED")
    raise SystemExit(1)

print("\nALL RELATEDNESS REPORTING CHECKS PASSED")

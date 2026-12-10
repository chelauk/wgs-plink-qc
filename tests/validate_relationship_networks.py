#!/usr/bin/env python3
"""Regression tests for synthetic graphical relationship networks."""

import argparse
import csv
import math
from collections import Counter
from pathlib import Path


parser = argparse.ArgumentParser()
parser.add_argument("--results", required=True, type=Path)
args = parser.parse_args()

checks = 0
failures = []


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


NETWORKS = {
    "repeat": 0.354,
    "first": 0.177,
    "second": 0.0884,
    "third": 0.0442,
}

SAMPLES = {
    f"S{i:04d}" for i in range(1, 101)
}

REPEATS = {
    ("S0001", "S0097"),
    ("S0002", "S0098"),
}

EXPECTED_EDGES = {
    "repeat": 2,
    "first": 2,
    "second": 2,
    "third": 101,
}

EXPECTED_COMPONENTS = {
    "repeat": 98,
    "first": 98,
    "second": 98,
    "third": 1,
}


# 1. Output files

tables = [
    "network_nodes.tsv",
    "network_edges.tsv",
    "network_sensitivity.tsv",
    "network_validation.tsv",
]

figures = [
    f"network_{network}.{extension}"
    for network in NETWORKS
    for extension in ("png", "svg")
]

for filename in tables + figures:

    path = args.results / filename

    check(
        path.is_file() and path.stat().st_size > 0,
        filename,
    )


# 2. Table dimensions

nodes = read_table("network_nodes.tsv")
edges = read_table("network_edges.tsv")
sensitivity = read_table("network_sensitivity.tsv")
validation = read_table("network_validation.tsv")

check(len(nodes) == 400, "400 cumulative node records")
check(len(edges) == 107, "107 cumulative edge records")
check(len(sensitivity) == 4, "Four sensitivity records")
check(len(validation) == 4, "Four validation records")

check(
    all(row["validation"] == "PASS" for row in validation),
    "All network validations passed",
)

check(
    {row["network"] for row in sensitivity} == set(NETWORKS),
    "Complete sensitivity network set",
)

check(
    {row["network"] for row in validation} == set(NETWORKS),
    "Complete validation network set",
)

sensitivity_index = {
    row["network"]: row for row in sensitivity
}

validation_index = {
    row["network"]: row for row in validation
}


# 3. Independent topology reconstruction

def components_from_edges(samples, pair_set):

    adjacency = {
        iid: set() for iid in samples
    }

    for a, b in pair_set:
        adjacency[a].add(b)
        adjacency[b].add(a)

    remaining = set(samples)
    components = []

    while remaining:

        root = min(remaining)
        remaining.remove(root)

        component = {root}
        stack = [root]

        while stack:

            node = stack.pop()

            for neighbour in adjacency[node]:

                if neighbour in remaining:

                    remaining.remove(neighbour)
                    component.add(neighbour)
                    stack.append(neighbour)

        components.append(frozenset(component))

    return components


pair_sets = {}

for network, threshold in NETWORKS.items():

    selected_nodes = [
        row for row in nodes
        if row["network"] == network
    ]

    selected_edges = [
        row for row in edges
        if row["network"] == network
    ]

    node_index = {
        row["IID"]: row
        for row in selected_nodes
    }

    check(
        len(selected_nodes) == 100
        and set(node_index) == SAMPLES,
        f"{network}: complete sample set",
    )

    check(
        len(selected_nodes) == len(node_index),
        f"{network}: unique node identifiers",
    )

    check(
        all(
            math.isclose(float(row["threshold"]), threshold)
            for row in selected_nodes + selected_edges
        ),
        f"{network}: consistent threshold",
    )

    pair_set = {
        tuple(sorted([row["IID1"], row["IID2"]]))
        for row in selected_edges
    }

    pair_sets[network] = pair_set

    check(
        len(pair_set) == len(selected_edges),
        f"{network}: unique unordered edges",
    )

    check(
        len(pair_set) == EXPECTED_EDGES[network],
        f"{network}: expected edge count",
    )

    check(
        all(
            a != b and a in SAMPLES and b in SAMPLES
            for a, b in pair_set
        ),
        f"{network}: valid edge endpoints",
    )

    check(
        all(
            float(row["KINSHIP"]) >= threshold
            for row in selected_edges
        ),
        f"{network}: kinship threshold respected",
    )

    degree = Counter()

    for a, b in pair_set:

        degree[a] += 1
        degree[b] += 1

    check(
        all(
            degree[iid] == int(node_index[iid]["degree"])
            for iid in SAMPLES
        ),
        f"{network}: node degrees reconcile",
    )

    check(
        sum(degree.values()) == 2 * len(pair_set),
        f"{network}: degree sum reconciles",
    )

    check(
        all(
            int(node_index[iid]["isolated"])
            == int(degree[iid] == 0)
            for iid in SAMPLES
        ),
        f"{network}: isolate status reconciles",
    )

    reconstructed = components_from_edges(
        SAMPLES, pair_set
    )

    check(
        len(reconstructed) == EXPECTED_COMPONENTS[network],
        f"{network}: expected component count",
    )

    exported = {}

    for row in selected_nodes:

        exported.setdefault(
            row["component_id"], set()
        ).add(row["IID"])

    check(
        set(map(frozenset, exported.values()))
        == set(reconstructed),
        f"{network}: component memberships reconcile",
    )

    report = validation_index[network]

    metrics = {
        "edges": len(pair_set),
        "components_including_isolates": len(reconstructed),
        "nontrivial_components": sum(
            len(c) > 1 for c in reconstructed
        ),
        "isolated_samples": sum(
            degree[iid] == 0 for iid in SAMPLES
        ),
        "connected_samples": sum(
            degree[iid] > 0 for iid in SAMPLES
        ),
        "largest_component": max(map(len, reconstructed)),
        "degree_sum": sum(degree.values()),
    }

    for metric, observed in metrics.items():

        check(
            int(report[metric]) == observed,
            f"{network}: {metric} reconciles",
        )

    # 4. Sensitivity diagnostics

    diagnostic = sensitivity_index[network]

    hub = min(
        SAMPLES,
        key=lambda iid: (-degree[iid], iid),
    )

    check(
        diagnostic["highest_degree_sample"] == hub,
        f"{network}: deterministic hub selection",
    )

    remaining_edges = {
        pair for pair in pair_set
        if hub not in pair
    }

    check(
        int(diagnostic["edges_before"]) == len(pair_set),
        f"{network}: original edge count reconciles",
    )

    check(
        int(diagnostic["incident_edges"]) == degree[hub],
        f"{network}: incident edges reconcile",
    )

    check(
        math.isclose(
            float(diagnostic["incident_edge_fraction"]),
            degree[hub] / len(pair_set),
            rel_tol=1e-10,
        ),
        f"{network}: incident-edge fraction reconciles",
    )

    check(
        int(diagnostic["edges_after_diagnostic_removal"])
        == len(remaining_edges),
        f"{network}: residual edge count reconciles",
    )


# 5. Cumulative network structure

check(
    pair_sets["repeat"] == REPEATS,
    "Expected engineered repeat pairs",
)

check(
    pair_sets["repeat"]
    <= pair_sets["first"]
    <= pair_sets["second"]
    <= pair_sets["third"],
    "Nested cumulative networks",
)

check(
    pair_sets["repeat"]
    == pair_sets["first"]
    == pair_sets["second"],
    "No additional first- or second-degree candidates",
)

third = pair_sets["third"]

expected_star = {
    tuple(sorted([iid, "S0099"]))
    for iid in SAMPLES
    if iid != "S0099"
}

check(
    third == expected_star | REPEATS,
    "Third-degree network contains expected star and repeats",
)

check(
    len(expected_star) == 99,
    "99 edges incident on S0099",
)

residual = {
    pair for pair in third
    if "S0099" not in pair
}

check(
    residual == REPEATS,
    "Diagnostic removal leaves exactly two repeat pairs",
)

residual_components = components_from_edges(
    SAMPLES, residual
)

check(
    len(residual_components) == 98,
    "Residual graph contains 98 components including isolates",
)

check(
    sum(len(c) > 1 for c in residual_components) == 2,
    "Residual graph contains two nontrivial components",
)


# 6. Final result

print(f"\nTotal checks: {checks}")
print(f"Passed: {checks - len(failures)}")
print(f"Failed: {len(failures)}")

if failures:
    raise SystemExit(1)

print("\nALL RELATIONSHIP NETWORK CHECKS PASSED")

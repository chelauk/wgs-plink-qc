#!/usr/bin/env python3
"""Validated graphical reporting of KING candidate networks."""

import argparse
import math
from collections import defaultdict, Counter
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D

from common import read_table, numeric_columns, save_figure


NETWORKS = {
    "repeat": 0.354,
    "first": 0.177,
    "second": 0.0884,
    "third": 0.0442,
}

EDGE_COLORS = {
    "repeat": "#8055A6",
    "first": "#C45345",
    "second": "#E49B40",
    "third": "#A0A8B3",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def write_table(df, path):
    df.to_csv(
        path, sep="\t", index=False, na_rep="NA"
    )


def relationship_class(kinship):
    for name, threshold in NETWORKS.items():
        if kinship >= threshold:
            return name
    return "below_third"


def connected_components(samples, adjacency):
    remaining = set(samples)
    components = []

    while remaining:

        root = min(remaining)
        remaining.remove(root)

        stack = [root]
        members = {root}

        while stack:

            node = stack.pop()

            for neighbour in sorted(adjacency[node]):

                if neighbour in remaining:
                    remaining.remove(neighbour)
                    members.add(neighbour)
                    stack.append(neighbour)

        components.append(frozenset(members))

    return sorted(
        components,
        key=lambda c: (-len(c), min(c)),
    )


def component_layout(components, adjacency):
    """Deterministic radial layout for nontrivial components."""

    connected = [
        c for c in components if len(c) > 1
    ]

    positions = {}

    if not connected:
        return positions

    columns = math.ceil(math.sqrt(len(connected)))

    for index, component in enumerate(connected):

        cx = (index % columns) * 3.2
        cy = -(index // columns) * 3.2

        ranked = sorted(
            component,
            key=lambda iid: (
                -len(adjacency[iid]), iid
            ),
        )

        if len(ranked) == 2:

            positions[ranked[0]] = (cx - 0.7, cy)
            positions[ranked[1]] = (cx + 0.7, cy)
            continue

        # Highly connected components are easier to inspect
        # when their dominant node is placed centrally.

        hub = ranked[0]

        if len(adjacency[hub]) >= 0.5 * (len(ranked) - 1):

            positions[hub] = (cx, cy)
            peripheral = ranked[1:]

        else:
            peripheral = ranked

        angles = np.linspace(
            0, 2 * np.pi,
            len(peripheral),
            endpoint=False,
        )

        for iid, angle in zip(peripheral, angles):

            positions[iid] = (
                cx + np.cos(angle),
                cy + np.sin(angle),
            )

    return positions


def plot_network(
    name,
    threshold,
    samples,
    edges,
    adjacency,
    components,
    qc,
    outdir,
):

    positions = component_layout(
        components, adjacency
    )

    fig, ax = plt.subplots(figsize=(11, 9))

    connected = sorted(positions)

    if not connected:

        ax.text(
            0.5, 0.5,
            "No candidate relationships at this threshold",
            ha="center",
            va="center",
            transform=ax.transAxes,
        )

    else:

        for category in reversed(list(NETWORKS)):

            segments = [
                [
                    positions[row.IID1],
                    positions[row.IID2],
                ]
                for row in edges.itertuples(index=False)
                if row.RELATIONSHIP_CLASS == category
            ]

            if segments:

                collection = LineCollection(
                    segments,
                    colors=EDGE_COLORS[category],
                    linewidths=1.8 if category == "repeat" else 0.8,
                    alpha=0.8 if category == "repeat" else 0.4,
                    zorder=1,
                )

                ax.add_collection(collection)

        degree = np.array([
            len(adjacency[iid])
            for iid in connected
        ])

        x = [positions[iid][0] for iid in connected]
        y = [positions[iid][1] for iid in connected]

        heterozygosity = np.array([
            float(qc.loc[iid, "PANEL_HET_RATE"])
            for iid in connected
        ])

        review = np.array([
            int(qc.loc[iid, "REVIEW_SAMPLE_QC"])
            for iid in connected
        ])

        # Use the same cohort-wide colour scale for every
        # threshold so colours remain comparable.

        finite_het = qc["PANEL_HET_RATE"].dropna()

        vmin = float(finite_het.min()) if len(finite_het) else 0
        vmax = float(finite_het.max()) if len(finite_het) else 1

        if vmax <= vmin:
            vmin, vmax = 0, 1

        sizes = 30 + 22 * np.sqrt(degree)

        cmap = plt.get_cmap("viridis").copy()
        cmap.set_bad("#BDBDBD")

        nodes = ax.scatter(
            x,
            y,
            c=np.ma.masked_invalid(heterozygosity),
            s=sizes,
            cmap=cmap,
            vmin=vmin,
            vmax=vmax,
            edgecolors=[
                "#C45345" if flag else "#333333"
                for flag in review
            ],
            linewidths=[
                1.8 if flag else 0.4
                for flag in review
            ],
            plotnonfinite=True,
            zorder=3,
        )

        fig.colorbar(
            nodes,
            ax=ax,
            shrink=0.65,
            label="Panel heterozygosity",
        )

        # Limit the number of labels for large cohorts.

        repeat_members = set(
            edges.loc[
                edges["RELATIONSHIP_CLASS"].eq("repeat"),
                "IID1",
            ]
        ) | set(
            edges.loc[
                edges["RELATIONSHIP_CLASS"].eq("repeat"),
                "IID2",
            ]
        )

        high_degree = sorted(
            connected,
            key=lambda iid: (
                -len(adjacency[iid]), iid
            ),
        )[:5]

        if len(connected) <= 20:

            labels = connected

        else:

            candidates = repeat_members | set(high_degree)

            labels = sorted(
                candidates,
                key=lambda iid: (
                    -len(adjacency[iid]), iid
                ),
            )[:20]

        for iid in labels:

            px, py = positions[iid]

            ax.annotate(
                iid,
                (px, py),
                xytext=(5, 5),
                textcoords="offset points",
                fontsize=7,
                zorder=4,
            )

        handles = [
            Line2D(
                [0], [0],
                color=EDGE_COLORS[category],
                linewidth=2,
                label=f"{category.capitalize()} candidate",
            )
            for category in NETWORKS
            if category in set(edges["RELATIONSHIP_CLASS"])
        ]

        handles.append(
            Line2D(
                [0], [0],
                marker="o",
                color="none",
                markerfacecolor="#BBBBBB",
                markeredgecolor="#C45345",
                markeredgewidth=1.8,
                label="Sample QC review",
            )
        )

        ax.legend(
            handles=handles,
            loc="upper center",
            bbox_to_anchor=(0.5, -0.02),
            fontsize=8,
            ncol=2,
        )

        ax.autoscale()
        ax.margins(0.18)
        ax.set_aspect("equal")

    isolated = len(samples) - len(connected)

    ax.set_title(
        f"KING {name} candidate network\n"
        f"Kinship threshold >= {threshold:g}\n"
        f"{len(edges)} edges; "
        f"{len(connected)} connected samples; "
        f"{isolated} isolates not displayed"
    )

    ax.set_axis_off()

    save_figure(
        fig,
        outdir / f"network_{name}",
    )


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--relatedness-results",
        required=True, type=Path,
    )

    parser.add_argument(
        "--integrated-results",
        required=True, type=Path,
    )

    parser.add_argument(
        "--expected-n",
        required=True, type=int,
    )

    parser.add_argument(
        "--outdir",
        required=True, type=Path,
    )

    args = parser.parse_args()

    args.outdir.mkdir(
        parents=True, exist_ok=True
    )

    rel = args.relatedness_results

    qc = read_table(
        args.integrated_results
        / "integrated_sample_qc.tsv"
    )

    pairs = read_table(rel / "related_pairs.tsv")

    summary = read_table(rel / "network_summary.tsv")

    component_table = read_table(
        rel / "relationship_components.tsv"
    )

    memberships = read_table(
        rel / "relationship_component_members.tsv"
    )

    require(
        len(qc) == args.expected_n,
        "Unexpected sample count",
    )

    require(
        qc["IID"].is_unique,
        "Duplicate sample identifiers",
    )

    require(
        not qc["IID"].str.strip().eq("").any(),
        "Empty sample identifier",
    )

    qc = numeric_columns(qc, [
        "PANEL_HET_RATE",
        "PANEL_F",
        "F_MISS",
        "KINSHIP_MEDIAN",
        "REVIEW_SAMPLE_QC",
        "N_GE_REPEAT",
        "N_GE_FIRST",
        "N_GE_SECOND",
        "N_GE_THIRD",
    ]).set_index("IID")

    require(
        qc["REVIEW_SAMPLE_QC"].isin([0, 1]).all(),
        "Invalid sample QC review indicator",
    )

    samples = set(qc.index)

    pairs = numeric_columns(
        pairs, ["KINSHIP"]
    )

    require(
        np.isfinite(pairs["KINSHIP"]).all(),
        "Nonfinite kinship estimate",
    )

    seen = set()

    for row in pairs.itertuples(index=False):

        a, b = row.IID1, row.IID2

        require(
            a in samples and b in samples,
            "Unknown sample in relationship table",
        )

        require(a != b, "Self-comparison detected")

        pair = tuple(sorted([a, b]))

        require(
            pair not in seen,
            "Duplicate relationship pair",
        )

        seen.add(pair)

        require(
            row.KINSHIP >= NETWORKS["third"],
            "Unexpected below-threshold relationship",
        )

        require(
            relationship_class(row.KINSHIP)
            == row.RELATIONSHIP_CLASS,
            "Relationship class mismatch",
        )

    require(
        len(summary) == len(NETWORKS)
        and set(summary["network"]) == set(NETWORKS),
        "Unexpected network summary",
    )

    require(
        set(component_table["network"]) == set(NETWORKS)
        and set(memberships["network"]) == set(NETWORKS),
        "Unexpected component network labels",
    )

    summary = summary.set_index("network")

    node_rows = []
    edge_rows = []
    sensitivity_rows = []
    validation_rows = []

    for name, threshold in NETWORKS.items():

        edges = pairs.loc[
            pairs["KINSHIP"].ge(threshold)
        ].copy()

        adjacency = {
            iid: set() for iid in samples
        }

        for row in edges.itertuples(index=False):

            adjacency[row.IID1].add(row.IID2)
            adjacency[row.IID2].add(row.IID1)

        components = connected_components(
            samples, adjacency
        )

        degree = {
            iid: len(adjacency[iid])
            for iid in samples
        }

        isolates = sum(
            value == 0 for value in degree.values()
        )

        expected = summary.loc[name]

        require(
            math.isclose(
                float(expected["threshold"]),
                threshold,
            ),
            f"{name}: threshold mismatch",
        )

        metrics = {
            "edges": len(edges),
            "components_including_isolates": len(components),
            "nontrivial_components": sum(
                len(c) > 1 for c in components
            ),
            "isolated_samples": isolates,
            "connected_samples": len(samples) - isolates,
            "largest_component": max(
                map(len, components), default=0
            ),
        }

        for metric, observed in metrics.items():

            require(
                observed == int(expected[metric]),
                f"{name}: {metric} mismatch",
            )

        require(
            sum(degree.values()) == 2 * len(edges),
            f"{name}: degree sum mismatch",
        )

        degree_column = f"N_GE_{name.upper()}"

        require(
            all(
                degree[iid] == qc.loc[iid, degree_column]
                for iid in samples
            ),
            f"{name}: per-sample degree mismatch",
        )

        # Independently reconcile connected-component
        # membership with the upstream component tables.

        members = memberships.loc[
            memberships["network"].eq(name)
        ]

        require(
            len(members) == len(samples)
            and members["IID"].is_unique
            and set(members["IID"]) == samples,
            f"{name}: invalid component membership",
        )

        reported_components = {
            cid: frozenset(group["IID"])
            for cid, group in members.groupby("component_id")
        }

        require(
            set(reported_components.values())
            == set(components),
            f"{name}: connected components disagree",
        )

        component_ids = dict(
            zip(members["IID"], members["component_id"])
        )

        upstream = component_table.loc[
            component_table["network"].eq(name)
        ]

        require(
            upstream["component_id"].is_unique
            and set(upstream["component_id"])
            == set(reported_components),
            f"{name}: component identifiers disagree",
        )

        for row in upstream.itertuples(index=False):

            group = reported_components[row.component_id]

            component_edges = sum(
                degree[iid] for iid in group
            ) // 2

            require(
                len(group) == int(row.sample_records),
                f"{name}: component size mismatch",
            )

            require(
                component_edges == int(row.edges),
                f"{name}: component edge count mismatch",
            )

        for iid in sorted(samples):

            node_rows.append({
                "network": name,
                "threshold": threshold,
                "IID": iid,
                "component_id": component_ids[iid],
                "degree": degree[iid],
                "isolated": int(degree[iid] == 0),
                "PANEL_HET_RATE":
                    qc.loc[iid, "PANEL_HET_RATE"],
                "PANEL_F":
                    qc.loc[iid, "PANEL_F"],
                "F_MISS":
                    qc.loc[iid, "F_MISS"],
                "KINSHIP_MEDIAN":
                    qc.loc[iid, "KINSHIP_MEDIAN"],
                "REVIEW_SAMPLE_QC":
                    qc.loc[iid, "REVIEW_SAMPLE_QC"],
            })

        for row in edges.to_dict("records"):

            edge_rows.append({
                "network": name,
                "threshold": threshold,
                **row,
            })

        # Diagnostic only: remove the incident edges of the
        # highest-degree node from the existing graph.
        # No genotype or KING recalculation is performed.

        hub = min(
            samples,
            key=lambda iid: (-degree[iid], iid),
        )

        incident_edges = degree[hub]

        sensitivity_rows.append({
            "network": name,
            "highest_degree_sample":
                hub if incident_edges else "NA",
            "edges_before": len(edges),
            "incident_edges": incident_edges,
            "incident_edge_fraction":
                incident_edges / len(edges)
                if len(edges) else np.nan,
            "edges_after_diagnostic_removal":
                len(edges) - incident_edges,
        })

        validation_rows.append({
            "network": name,
            "threshold": threshold,
            **metrics,
            "degree_sum": sum(degree.values()),
            "validation": "PASS",
        })

        plot_network(
            name, threshold, samples,
            edges, adjacency, components,
            qc, args.outdir,
        )

        print(
            f"PASS\t{name}\t"
            f"{len(edges)} edges\t"
            f"{len(components)} components"
        )

    write_table(
        pd.DataFrame(node_rows),
        args.outdir / "network_nodes.tsv",
    )

    write_table(
        pd.DataFrame(
            edge_rows,
            columns=[
                "network",
                "threshold",
                *pairs.columns,
            ],
        ),
        args.outdir / "network_edges.tsv",
    )

    write_table(
        pd.DataFrame(sensitivity_rows),
        args.outdir / "network_sensitivity.tsv",
    )

    write_table(
        pd.DataFrame(validation_rows),
        args.outdir / "network_validation.tsv",
    )

    print("\nNetwork sensitivity diagnostics:")

    print(
        pd.DataFrame(sensitivity_rows)
        .to_string(index=False)
    )

    print(f"\nResults written to: {args.outdir}")


if __name__ == "__main__":
    main()

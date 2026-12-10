#!/usr/bin/env python3
"""Autosomal KING relatedness and relationship network reporting."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from common import (
    read_table,
    numeric_columns,
    histogram,
    save_figure,
)

import matplotlib.pyplot as plt


THRESHOLDS = {
    "repeat": 0.354,
    "first": 0.177,
    "second": 0.0884,
    "third": 0.0442,
}

CLASSES = [
    "repeat",
    "first",
    "second",
    "third",
    "below_third",
]


def relationship_class(values):
    return np.select(
        [
            values >= 0.354,
            values >= 0.177,
            values >= 0.0884,
            values >= 0.0442,
        ],
        [
            "repeat",
            "first",
            "second",
            "third",
        ],
        default="below_third",
    )


def connected_components(samples, pairs):
    """Return connected components, including isolated samples."""

    adjacency = {sample: set() for sample in samples}

    for a, b in pairs:
        adjacency[a].add(b)
        adjacency[b].add(a)

    visited = set()
    components = []

    for sample in sorted(samples):
        if sample in visited:
            continue

        stack = [sample]
        component = []
        visited.add(sample)

        while stack:
            current = stack.pop()
            component.append(current)

            for neighbour in adjacency[current]:
                if neighbour not in visited:
                    visited.add(neighbour)
                    stack.append(neighbour)

        components.append(sorted(component))

    return sorted(
        components,
        key=lambda c: (-len(c), c[0]),
    )


def write_table(df, path):
    df.to_csv(
        path,
        sep="\t",
        index=False,
        na_rep="NA",
    )


def scatter(x, y, xlabel, ylabel, title, prefix):
    fig, ax = plt.subplots(figsize=(7, 5))

    ax.scatter(
        x, y,
        s=18,
        alpha=0.55,
        color="#4C78A8",
        rasterized=True,
    )

    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)

    save_figure(fig, prefix)


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("--results", required=True, type=Path)
    parser.add_argument("--sample-results", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--expected-n", required=True, type=int)
    parser.add_argument("--panel-markers", required=True, type=int)

    args = parser.parse_args()

    if args.expected_n < 2:
        parser.error("--expected-n must be at least 2")

    if args.panel_markers <= 0:
        parser.error("--panel-markers must be positive")

    args.outdir.mkdir(parents=True, exist_ok=True)

    # ---------------------------------------------------------
    # 1. Load sample QC data
    # ---------------------------------------------------------

    qc = read_table(
        args.sample_results / "master_sample_qc.tsv"
    )

    if (
        qc["IID"].duplicated().any()
        or qc["IID"].str.strip().eq("").any()
    ):
        raise ValueError("Invalid or nonunique IID values")

    if len(qc) != args.expected_n:
        raise ValueError("Unexpected sample count")

    qc = numeric_columns(
        qc,
        [
            "F_MISS",
            "PANEL_HET_RATE",
            "PANEL_F",
        ],
    )

    samples = sorted(qc["IID"])
    sample_set = set(samples)

    # ---------------------------------------------------------
    # 2. Load and validate KING results
    # ---------------------------------------------------------

    king = read_table(
        args.results / "05_07_structure/king.kin0"
    )

    king = numeric_columns(
        king,
        ["NSNP", "HETHET", "IBS0", "KINSHIP"],
    )

    numeric = ["NSNP", "HETHET", "IBS0", "KINSHIP"]

    if not np.isfinite(king[numeric]).all().all():
        raise ValueError("Nonfinite KING statistics")

    if not (
        set(king["IID1"]) | set(king["IID2"])
    ) <= sample_set:
        raise ValueError("Unknown KING sample identifier")

    if king["IID1"].eq(king["IID2"]).any():
        raise ValueError("KING self-comparisons detected")

    count_columns = ["NSNP", "HETHET", "IBS0"]

    if (king[count_columns] < 0).any().any():
        raise ValueError("Negative KING count")

    if (
        king[count_columns] % 1 != 0
    ).any().any():
        raise ValueError("Noninteger KING count")

    if (
        (king["NSNP"] <= 0).any()
        or (king["NSNP"] > args.panel_markers).any()
    ):
        raise ValueError("Invalid jointly observed SNP count")

    if (
        king["HETHET"] + king["IBS0"] > king["NSNP"]
    ).any():
        raise ValueError("Inconsistent KING genotype counts")

    king[count_columns] = king[count_columns].astype("int64")

    # Canonical ordering for unordered sample pairs.

    pairs = np.sort(
        king[["IID1", "IID2"]].to_numpy(dtype=str),
        axis=1,
    )

    king["IID1"] = pairs[:, 0]
    king["IID2"] = pairs[:, 1]

    if king.duplicated(["IID1", "IID2"]).any():
        raise ValueError("Duplicate unordered KING pairs")

    expected_pairs = (
        args.expected_n * (args.expected_n - 1) // 2
    )

    if len(king) != expected_pairs:
        raise ValueError(
            f"Expected {expected_pairs} pairs, "
            f"observed {len(king)}"
        )

    king["IBS0_RATE"] = king["IBS0"] / king["NSNP"]
    king["HETHET_RATE"] = king["HETHET"] / king["NSNP"]

    king["JOINT_CALL_RATE"] = (
        king["NSNP"] / args.panel_markers
    )

    king["RELATIONSHIP_CLASS"] = relationship_class(
        king["KINSHIP"]
    )

    king = king.sort_values(["IID1", "IID2"])

    # ---------------------------------------------------------
    # 3. Relationship class summary
    # ---------------------------------------------------------

    class_counts = (
        king["RELATIONSHIP_CLASS"]
        .value_counts()
        .reindex(CLASSES, fill_value=0)
    )

    class_summary = pd.DataFrame({
        "relationship_class": CLASSES,
        "pairs": class_counts.to_numpy(),
        "fraction": class_counts.to_numpy() / len(king),
    })

    write_table(
        class_summary,
        args.outdir / "relationship_classes.tsv",
    )

    summary = {
        "sample_records": len(samples),
        "panel_markers": args.panel_markers,
        "expected_pairs": expected_pairs,
        "observed_pairs": len(king),
        "kinship_min": king["KINSHIP"].min(),
        "kinship_median": king["KINSHIP"].median(),
        "kinship_max": king["KINSHIP"].max(),
        "joint_snps_min": king["NSNP"].min(),
        "joint_snps_max": king["NSNP"].max(),
    }

    for label, threshold in THRESHOLDS.items():
        summary[f"pairs_ge_{label}"] = int(
            king["KINSHIP"].ge(threshold).sum()
        )

    # ---------------------------------------------------------
    # 4. Candidate related pairs
    # ---------------------------------------------------------

    related = king.loc[
        king["KINSHIP"] >= THRESHOLDS["third"]
    ].sort_values("KINSHIP", ascending=False)

    repeats = related.loc[
        related["KINSHIP"] >= THRESHOLDS["repeat"]
    ]

    write_table(
        related,
        args.outdir / "related_pairs.tsv",
    )

    write_table(
        repeats,
        args.outdir / "repeat_candidates.tsv",
    )

    # ---------------------------------------------------------
    # 5. Sample-level relatedness statistics
    # ---------------------------------------------------------

    left = king.rename(columns={
        "IID1": "IID",
        "IID2": "PARTNER",
    })

    right = king.rename(columns={
        "IID2": "IID",
        "IID1": "PARTNER",
    })

    long = pd.concat(
        [left, right],
        ignore_index=True,
    )

    rows = []

    for sample, group in long.groupby("IID", sort=True):

        row = {
            "IID": sample,
            "N_PAIRS": len(group),
            "KINSHIP_MIN": group["KINSHIP"].min(),
            "KINSHIP_MEAN": group["KINSHIP"].mean(),
            "KINSHIP_MEDIAN": group["KINSHIP"].median(),
            "KINSHIP_MAX": group["KINSHIP"].max(),
            "IBS0_RATE_MEDIAN": group["IBS0_RATE"].median(),
            "NSNP_MIN": group["NSNP"].min(),
            "NSNP_MEDIAN": group["NSNP"].median(),
        }

        for label in CLASSES:
            row[f"N_CLASS_{label.upper()}"] = int(
                group["RELATIONSHIP_CLASS"].eq(label).sum()
            )

        for label, threshold in THRESHOLDS.items():
            n = int(group["KINSHIP"].ge(threshold).sum())

            row[f"N_GE_{label.upper()}"] = n

        row["RELATED_FRACTION"] = (
            row["N_GE_THIRD"] / len(group)
        )

        rows.append(row)

    sample_stats = pd.DataFrame(rows)

    if not sample_stats["N_PAIRS"].eq(
        args.expected_n - 1
    ).all():
        raise ValueError("Incomplete per-sample comparisons")

    for label, threshold in THRESHOLDS.items():

        observed = sample_stats[
            f"N_GE_{label.upper()}"
        ].sum()

        expected = 2 * king["KINSHIP"].ge(threshold).sum()

        if observed != expected:
            raise ValueError(
                f"Inconsistent {label} relationship degree"
            )

    sample_stats = sample_stats.merge(
        qc[
            [
                "IID",
                "F_MISS",
                "PANEL_HET_RATE",
                "PANEL_F",
            ]
        ],
        on="IID",
        validate="one_to_one",
    )

    write_table(
        sample_stats,
        args.outdir / "sample_relatedness.tsv",
    )

    # ---------------------------------------------------------
    # 6. Connected components at multiple thresholds
    # ---------------------------------------------------------

    component_rows = []
    member_rows = []
    network_rows = []

    for label, threshold in THRESHOLDS.items():

        edges = king.loc[
            king["KINSHIP"] >= threshold,
            ["IID1", "IID2"],
        ]

        components = connected_components(
            samples,
            edges.itertuples(index=False, name=None),
        )

        sizes = [len(c) for c in components]

        network_rows.append({
            "network": label,
            "threshold": threshold,
            "edges": len(edges),
            "components_including_isolates": len(components),
            "nontrivial_components": sum(s > 1 for s in sizes),
            "isolated_samples": sum(s == 1 for s in sizes),
            "connected_samples": sum(s for s in sizes if s > 1),
            "largest_component": max(sizes),
        })

        membership = {}

        for index, component in enumerate(components, 1):
            component_id = f"{label}_{index:04d}"

            for sample in component:
                membership[sample] = component_id

        edge_counts = (
            edges["IID1"].map(membership).value_counts()
        )

        for index, component in enumerate(components, 1):

            component_id = f"{label}_{index:04d}"

            component_rows.append({
                "network": label,
                "threshold": threshold,
                "component_id": component_id,
                "sample_records": len(component),
                "edges": int(edge_counts.get(component_id, 0)),
            })

            for sample in component:
                member_rows.append({
                    "network": label,
                    "component_id": component_id,
                    "IID": sample,
                })

    write_table(
        pd.DataFrame(network_rows),
        args.outdir / "network_summary.tsv",
    )

    write_table(
        pd.DataFrame(component_rows),
        args.outdir / "relationship_components.tsv",
    )

    write_table(
        pd.DataFrame(member_rows),
        args.outdir / "relationship_component_members.tsv",
    )

    write_table(
        pd.DataFrame(
            [(k, str(v)) for k, v in summary.items()],
            columns=["metric", "value"],
        ),
        args.outdir / "relatedness_summary.tsv",
    )

    # ---------------------------------------------------------
    # 7. Kinship distribution
    # ---------------------------------------------------------

    fig, ax = plt.subplots(figsize=(8, 5))

    ax.hist(
        king["KINSHIP"],
        bins=150,
        color="#4C78A8",
    )

    for label, threshold in THRESHOLDS.items():
        ax.axvline(
            threshold,
            linestyle="--",
            linewidth=1,
            label=label,
        )

    ax.set_yscale("log")
    ax.set_xlabel("KING kinship coefficient")
    ax.set_ylabel("Sample pairs (log scale)")
    ax.set_title("Pairwise kinship distribution")
    ax.legend()

    save_figure(fig, args.outdir / "kinship_distribution")

    # ---------------------------------------------------------
    # 8. Pairwise IBS0 and kinship
    # ---------------------------------------------------------

    scatter(
        king["KINSHIP"],
        king["IBS0_RATE"],
        "KING kinship coefficient",
        "IBS0 / jointly observed SNPs",
        "Kinship versus IBS0",
        args.outdir / "kinship_vs_ibs0",
    )

    # ---------------------------------------------------------
    # 9. Integrated sample-level relatedness QC
    # ---------------------------------------------------------

    histogram(
        sample_stats["N_GE_THIRD"],
        "Candidate relatives (third degree or closer)",
        "Sample relationship degree",
        args.outdir / "relationship_degree",
    )

    scatter(
        sample_stats["PANEL_HET_RATE"],
        sample_stats["N_GE_THIRD"],
        "LD-pruned panel heterozygosity",
        "Candidate relatives (third degree or closer)",
        "Heterozygosity versus relationship degree",
        args.outdir / "heterozygosity_vs_degree",
    )

    scatter(
        sample_stats["PANEL_F"],
        sample_stats["KINSHIP_MEDIAN"],
        "LD-pruned panel F coefficient",
        "Median pairwise kinship",
        "Inbreeding coefficient versus median kinship",
        args.outdir / "panel_f_vs_median_kinship",
    )

    scatter(
        sample_stats["F_MISS"],
        sample_stats["N_GE_THIRD"],
        "Genome-wide missing genotype fraction",
        "Candidate relatives (third degree or closer)",
        "Missingness versus relationship degree",
        args.outdir / "missingness_vs_degree",
    )

    print(f"Sample records: {len(samples)}")
    print(f"Pairwise comparisons: {len(king)}")

    print("\nRelationship classes:")
    print(class_summary.to_string(index=False))

    print("\nRelationship networks:")
    print(pd.DataFrame(network_rows).to_string(index=False))

    print("\nMost connected samples:")
    print(
        sample_stats.sort_values(
            "N_GE_THIRD", ascending=False
        )[
            [
                "IID",
                "N_GE_THIRD",
                "RELATED_FRACTION",
                "KINSHIP_MEDIAN",
                "PANEL_HET_RATE",
                "PANEL_F",
            ]
        ].head(10).to_string(index=False)
    )

    print(f"\nResults written to: {args.outdir}")


if __name__ == "__main__":
    main()

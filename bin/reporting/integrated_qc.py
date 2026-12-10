#!/usr/bin/env python3
"""Integrate sample QC, relatedness, PCA and repeat concordance."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import (
    read_table,
    numeric_columns,
    robust_zscore,
    save_figure,
)


CORRELATION_METRICS = [
    "F_MISS",
    "SNP_BURDEN",
    "HET_SNP_CT",
    "HOM_ALT_SNP_CT",
    "DIPLOID_NONSNP_NONSYMBOLIC_CT",
    "DIPLOID_SINGLETON_CT",
    "TITV",
    "PANEL_HET_RATE",
    "PANEL_F",
    "KINSHIP_MEDIAN",
    "KINSHIP_MAX",
    "N_GE_THIRD",
    "NSNP_MIN",
    "PC1",
    "PC2",
    "MAX_PC_CONTRIBUTION",
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def write_table(df, path):
    df.to_csv(
        path,
        sep="\t",
        index=False,
        na_rep="NA",
    )


def validate_samples(df, expected_n, label):

    require(
        "IID" in df.columns,
        f"{label}: missing IID column",
    )

    require(
        len(df) == expected_n,
        f"{label}: unexpected sample count",
    )

    require(
        not df["IID"].duplicated().any(),
        f"{label}: duplicate IID",
    )

    require(
        not df["IID"].str.strip().eq("").any(),
        f"{label}: empty IID",
    )


def merge_checked(left, right, label):
    """Validate sample sets and reconcile overlapping metrics."""

    require(
        set(left["IID"]) == set(right["IID"]),
        f"{label}: inconsistent sample set",
    )

    left_indexed = left.set_index("IID")
    right_indexed = right.set_index("IID").reindex(
        left_indexed.index
    )

    overlapping = (
        set(left.columns)
        & set(right.columns)
        - {"IID"}
    )

    for column in sorted(overlapping):

        a = pd.to_numeric(
            left_indexed[column],
            errors="raise",
        )

        b = pd.to_numeric(
            right_indexed[column],
            errors="raise",
        )

        require(
            np.allclose(
                a.to_numpy(dtype=float),
                b.to_numpy(dtype=float),
                rtol=1e-8,
                atol=1e-10,
                equal_nan=True,
            ),
            f"{label}: inconsistent metric {column}",
        )

        print(f"PASS\t{label}\t{column} reconciled")

    return left.merge(
        right.drop(columns=list(overlapping)),
        on="IID",
        how="left",
        validate="one_to_one",
    )


def read_pair_table(path, sample_set):

    df = read_table(path)

    required = {"IID1", "IID2"}

    require(
        required <= set(df.columns),
        f"Missing pair identifiers: {path}",
    )

    pairs = {}

    for row in df.to_dict("records"):

        a = row["IID1"]
        b = row["IID2"]

        require(
            a in sample_set and b in sample_set,
            f"Unknown sample in {path}",
        )

        require(
            a != b,
            f"Self-comparison in {path}",
        )

        pair = tuple(sorted([a, b]))

        require(
            pair not in pairs,
            f"Duplicate pair in {path}",
        )

        pairs[pair] = row

    return pairs


def validate_concordance(row, label):

    fields = [
        "records",
        "jointly_called",
        "concordant",
        "discordant",
        "ibs0",
        "ibs1",
        "missing_in_one",
        "missing_in_both",
    ]

    counts = {
        field: int(row[field])
        for field in fields
    }

    require(
        all(v >= 0 for v in counts.values()),
        f"{label}: negative count",
    )

    require(
        counts["records"]
        == counts["jointly_called"]
        + counts["missing_in_one"]
        + counts["missing_in_both"],
        f"{label}: missingness identity failed",
    )

    require(
        counts["jointly_called"]
        == counts["concordant"]
        + counts["discordant"],
        f"{label}: genotype identity failed",
    )

    require(
        counts["discordant"]
        == counts["ibs0"] + counts["ibs1"],
        f"{label}: IBS identity failed",
    )

    joint = counts["jointly_called"]
    records = counts["records"]

    concordance = (
        counts["concordant"] / joint
        if joint else np.nan
    )

    joint_call_rate = (
        joint / records
        if records else np.nan
    )

    for field, expected in [
        ("concordance", concordance),
        ("joint_call_rate", joint_call_rate),
    ]:

        observed = (
            float(row[field])
            if row[field] not in ("NA", "", ".")
            else np.nan
        )

        require(
            np.isclose(
                observed,
                expected,
                rtol=1e-8,
                atol=1e-10,
                equal_nan=True,
            ),
            f"{label}: invalid {field}",
        )

    return {
        "concordance": concordance,
        "joint_call_rate": joint_call_rate,
        "discordant": counts["discordant"],
    }


def finite_min(values):

    values = [
        float(v) for v in values
        if np.isfinite(v)
    ]

    return min(values) if values else np.nan


def integrate_repeat_pairs(
    samples,
    candidates,
    genome,
    panel,
):

    per_sample = defaultdict(list)

    for pair, candidate in candidates.items():

        require(
            float(candidate["KINSHIP"]) >= 0.354,
            "Unexpected kinship in repeat candidates",
        )

        genome_metrics = (
            validate_concordance(
                genome[pair], "Genome concordance"
            )
            if pair in genome else None
        )

        panel_metrics = (
            validate_concordance(
                panel[pair], "Panel concordance"
            )
            if pair in panel else None
        )

        record = {
            "genome": genome_metrics,
            "panel": panel_metrics,
        }

        for sample in pair:
            per_sample[sample].append(record)

    rows = []

    for sample in samples:

        records = per_sample[sample]

        tested = [
            r for r in records
            if r["genome"] is not None
            and r["panel"] is not None
        ]

        genome_records = [
            r["genome"] for r in records
            if r["genome"] is not None
        ]

        panel_records = [
            r["panel"] for r in records
            if r["panel"] is not None
        ]

        if not records:
            status = "NO_REPEAT_CANDIDATES"

        elif len(tested) == len(records):
            status = "COMPLETE"

        elif not tested:
            status = "INCOMPLETE"

        else:
            status = "PARTIAL"

        rows.append({
            "IID": sample,
            "N_REPEAT_CANDIDATES": len(records),
            "N_REPEAT_PAIRS_TESTED": len(tested),
            "REPEAT_CONCORDANCE_STATUS": status,

            "REPEAT_GENOME_MIN_CONCORDANCE": finite_min(
                [r["concordance"] for r in genome_records]
            ),

            "REPEAT_PANEL_MIN_CONCORDANCE": finite_min(
                [r["concordance"] for r in panel_records]
            ),

            "REPEAT_GENOME_MIN_JOINT_CALL_RATE": finite_min(
                [r["joint_call_rate"] for r in genome_records]
            ),

            "REPEAT_GENOME_MAX_DISCORDANT": max(
                [r["discordant"] for r in genome_records],
                default=np.nan,
            ),
        })

    return pd.DataFrame(rows)


def correlation_matrix(df, method):

    matrix = df.corr(
        method=method,
        min_periods=3,
    )

    return matrix


def correlation_figure(matrix, method, prefix):

    fig, ax = plt.subplots(figsize=(12, 10))

    cmap = plt.get_cmap("coolwarm").copy()
    cmap.set_bad("#D9D9D9")

    image = ax.imshow(
        matrix.to_numpy(dtype=float),
        vmin=-1,
        vmax=1,
        cmap=cmap,
    )

    ax.set_xticks(
        range(len(matrix.columns)),
        labels=matrix.columns,
        rotation=90,
        fontsize=8,
    )

    ax.set_yticks(
        range(len(matrix.index)),
        labels=matrix.index,
        fontsize=8,
    )

    fig.colorbar(
        image,
        ax=ax,
        label=f"{method.capitalize()} correlation",
    )

    ax.set_title(
        f"Integrated sample QC: {method.capitalize()}"
    )

    save_figure(fig, prefix)


def main():

    parser = argparse.ArgumentParser()

    for argument in [
        "sample-results",
        "relatedness-results",
        "pca-results",
        "concordance-results",
        "outdir",
    ]:

        parser.add_argument(
            f"--{argument}",
            required=True,
            type=Path,
        )

    parser.add_argument(
        "--expected-n",
        required=True,
        type=int,
    )

    parser.add_argument(
        "--expected-pcs",
        default=20,
        type=int,
    )

    args = parser.parse_args()

    require(
        2 <= args.expected_pcs < args.expected_n,
        "Invalid PCA dimensions",
    )

    args.outdir.mkdir(
        parents=True, exist_ok=True
    )

    pcs = [
        f"PC{k}"
        for k in range(1, args.expected_pcs + 1)
    ]

    # -----------------------------------------------------
    # 1. Load and reconcile sample-level inputs
    # -----------------------------------------------------

    qc = read_table(
        args.sample_results / "master_sample_qc.tsv"
    )

    relatedness = read_table(
        args.relatedness_results / "sample_relatedness.tsv"
    )

    scores = read_table(
        args.pca_results / "pca_scores.tsv"
    )

    contributions = read_table(
        args.pca_results / "pca_sample_contributions.tsv"
    )

    for label, table in [
        ("Sample QC", qc),
        ("Relatedness", relatedness),
        ("PCA scores", scores),
        ("PCA contributions", contributions),
    ]:

        validate_samples(
            table, args.expected_n, label
        )

    integrated = merge_checked(
        qc, relatedness, "Relatedness"
    )

    integrated = merge_checked(
        integrated, scores, "PCA scores"
    )

    contributions = numeric_columns(
        contributions, pcs
    )

    matrix = contributions[pcs].to_numpy(dtype=float)

    require(
        np.isfinite(matrix).all(),
        "Nonfinite PCA contributions",
    )

    require(
        ((matrix >= 0) & (matrix <= 1)).all(),
        "Invalid PCA contribution",
    )

    require(
        np.allclose(
            matrix.sum(axis=0),
            1,
            atol=1e-8,
            rtol=1e-8,
        ),
        "PCA contributions do not sum to one",
    )

    contributions["MAX_PC_CONTRIBUTION"] = (
        matrix.max(axis=1)
    )

    contributions["MAX_PC_CONTRIBUTION_COMPONENT"] = [
        pcs[i] for i in matrix.argmax(axis=1)
    ]

    contributions = contributions.rename(columns={
        pc: f"{pc}_CONTRIBUTION"
        for pc in pcs
    })

    integrated = merge_checked(
        integrated,
        contributions,
        "PCA contributions",
    )

    sample_set = set(integrated["IID"])

    # -----------------------------------------------------
    # 2. Repeat candidate concordance
    # -----------------------------------------------------

    candidates = read_pair_table(
        args.relatedness_results
        / "repeat_candidates.tsv",
        sample_set,
    )

    genome = read_pair_table(
        args.concordance_results
        / "genome_concordance.tsv",
        sample_set,
    )

    panel = read_pair_table(
        args.concordance_results
        / "panel_concordance.tsv",
        sample_set,
    )

    repeat_stats = integrate_repeat_pairs(
        sorted(sample_set),
        candidates,
        genome,
        panel,
    )

    integrated = merge_checked(
        integrated,
        repeat_stats,
        "Repeat concordance",
    )

    require(
        (
            pd.to_numeric(integrated["N_GE_REPEAT"])
            == integrated["N_REPEAT_CANDIDATES"]
        ).all(),
        "Repeat candidate degree mismatch",
    )

    require(
        integrated["N_REPEAT_CANDIDATES"].sum()
        == 2 * len(candidates),
        "Repeat candidate counts do not reconcile",
    )

    # -----------------------------------------------------
    # 3. Exploratory relatedness outlier metrics
    # -----------------------------------------------------

    numeric = [
        *CORRELATION_METRICS,
        "N_ROBUST_OUTLIER_FLAGS",
        "N_ZERO_MAD_FLAGS",
        "N_UNDEFINED_METRICS",
    ]

    integrated = numeric_columns(
        integrated, numeric
    )

    for metric in [
        "KINSHIP_MEDIAN",
        "N_GE_THIRD",
        "MAX_PC_CONTRIBUTION",
    ]:

        integrated[f"RZ_{metric}"] = robust_zscore(
            integrated[metric]
        )[0]

    # -----------------------------------------------------
    # 4. Descriptive review indicators
    # -----------------------------------------------------

    integrated["REVIEW_SAMPLE_QC"] = (
        integrated["N_ROBUST_OUTLIER_FLAGS"].gt(0)
        | integrated["N_ZERO_MAD_FLAGS"].gt(0)
    ).astype(int)

    integrated["REVIEW_REPEAT_CANDIDATE"] = (
        integrated["N_REPEAT_CANDIDATES"].gt(0)
    ).astype(int)

    integrated["REVIEW_UNDEFINED_METRICS"] = (
        integrated["N_UNDEFINED_METRICS"].gt(0)
    ).astype(int)

    integrated["REVIEW_KINSHIP_MEDIAN_HIGH"] = (
        integrated["RZ_KINSHIP_MEDIAN"].gt(3.5)
    ).astype(int)

    integrated["REVIEW_CONNECTIVITY_HIGH"] = (
        integrated["RZ_N_GE_THIRD"].gt(3.5)
    ).astype(int)

    # Handle a zero-MAD connectivity distribution explicitly.

    degree = integrated["N_GE_THIRD"]

    degree_median = degree.median()

    degree_mad = (
        degree - degree_median
    ).abs().median()

    integrated["REVIEW_CONNECTIVITY_ZERO_MAD"] = (
        degree.gt(degree_median)
        & (degree_mad == 0)
    ).astype(int)

    integrated["REVIEW_PCA_CONTRIBUTION_HIGH"] = (
        integrated["RZ_MAX_PC_CONTRIBUTION"].gt(3.5)
    ).astype(int)

    review_columns = [
        column for column in integrated.columns
        if column.startswith("REVIEW_")
    ]

    integrated["N_REVIEW_INDICATORS"] = (
        integrated[review_columns].sum(axis=1)
    )

    integrated = integrated.sort_values("IID")

    write_table(
        integrated,
        args.outdir / "integrated_sample_qc.tsv",
    )

    review = integrated.loc[
        integrated["N_REVIEW_INDICATORS"].gt(0)
    ].sort_values(
        ["N_REVIEW_INDICATORS", "IID"],
        ascending=[False, True],
    )

    review_fields = [
        "IID",
        "F_MISS",
        "PANEL_HET_RATE",
        "PANEL_F",
        "KINSHIP_MEDIAN",
        "KINSHIP_MAX",
        "N_GE_THIRD",
        "N_REPEAT_CANDIDATES",
        "REPEAT_GENOME_MIN_CONCORDANCE",
        "MAX_PC_CONTRIBUTION",
        "MAX_PC_CONTRIBUTION_COMPONENT",
        *review_columns,
        "N_REVIEW_INDICATORS",
    ]

    write_table(
        review[review_fields],
        args.outdir / "sample_review_candidates.tsv",
    )

    # -----------------------------------------------------
    # 5. Integrated reporting summaries
    # -----------------------------------------------------

    summary = {
        "sample_records": len(integrated),
        "integrated_columns": len(integrated.columns),
        "repeat_candidate_pairs": len(candidates),
        "repeat_pairs_tested_both_datasets": len(
            set(candidates) & set(genome) & set(panel)
        ),
        "noncandidate_genome_comparisons": len(
            set(genome) - set(candidates)
        ),
        "noncandidate_panel_comparisons": len(
            set(panel) - set(candidates)
        ),
        "samples_with_review_indicators": len(review),
        "samples_without_review_indicators":
            len(integrated) - len(review),
    }

    for column in review_columns:
        summary[column] = int(
            integrated[column].sum()
        )

    write_table(
        pd.DataFrame(
            [(k, str(v)) for k, v in summary.items()],
            columns=["metric", "value"],
        ),
        args.outdir / "integrated_qc_summary.tsv",
    )

    # -----------------------------------------------------
    # 6. Integrated correlation matrices
    # -----------------------------------------------------

    correlation_data = integrated[
        CORRELATION_METRICS
    ].replace(
        [np.inf, -np.inf], np.nan
    )

    for method in ("pearson", "spearman"):

        matrix = correlation_matrix(
            correlation_data, method
        )

        matrix.to_csv(
            args.outdir
            / f"qc_{method}_correlations.tsv",
            sep="\t",
            index_label="metric",
            na_rep="NA",
        )

        correlation_figure(
            matrix,
            method,
            args.outdir
            / f"qc_{method}_heatmap",
        )

    # -----------------------------------------------------
    # 7. Missingness and relatedness diagnostics
    # -----------------------------------------------------

    fig, ax = plt.subplots(figsize=(8, 6))

    points = ax.scatter(
        integrated["PANEL_HET_RATE"],
        integrated["KINSHIP_MEDIAN"],
        c=integrated["N_GE_THIRD"],
        cmap="viridis",
        s=30,
        alpha=0.8,
    )

    fig.colorbar(
        points,
        ax=ax,
        label="Candidate relatives: third degree or closer",
    )

    ax.set_xlabel("Panel heterozygosity")
    ax.set_ylabel("Median KING kinship")
    ax.set_title(
        "Heterozygosity and systematic kinship elevation"
    )

    save_figure(
        fig,
        args.outdir / "heterozygosity_kinship_connectivity",
    )

    fig, ax = plt.subplots(figsize=(8, 6))

    repeat = integrated[
        "REVIEW_REPEAT_CANDIDATE"
    ].eq(1)

    ax.scatter(
        integrated.loc[~repeat, "F_MISS"],
        integrated.loc[~repeat, "MAX_PC_CONTRIBUTION"],
        s=25,
        alpha=0.65,
        label="Other samples",
    )

    if repeat.any():

        ax.scatter(
            integrated.loc[repeat, "F_MISS"],
            integrated.loc[repeat, "MAX_PC_CONTRIBUTION"],
            s=55,
            facecolors="none",
            edgecolors="#C45345",
            label="Repeat candidates",
        )

    ax.set_xlabel("Genome-wide missing genotype fraction")
    ax.set_ylabel("Maximum retained PC contribution")
    ax.legend()

    save_figure(
        fig,
        args.outdir / "missingness_vs_pca_contribution",
    )

    print("\nIntegrated QC summary:")

    for metric, value in summary.items():
        print(metric, value, sep="\t")

    print("\nRepeat concordance status:")

    print(
        integrated["REPEAT_CONCORDANCE_STATUS"]
        .value_counts()
        .to_string()
    )

    print("\nHighest-priority descriptive review records:")

    print(
        review[[
            "IID",
            "N_REVIEW_INDICATORS",
            "F_MISS",
            "PANEL_HET_RATE",
            "KINSHIP_MEDIAN",
            "N_GE_THIRD",
            "N_REPEAT_CANDIDATES",
        ]].head(15).to_string(index=False)
    )

    print(f"\nResults written to: {args.outdir}")


if __name__ == "__main__":
    main()

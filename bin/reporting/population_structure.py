#!/usr/bin/env python3
"""PCA reporting and integration with autosomal sample QC."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import (
    read_table,
    numeric_columns,
    save_figure,
)


QC_METRICS = [
    "F_MISS",
    "PANEL_HET_RATE",
    "PANEL_F",
    "KINSHIP_MEDIAN",
    "KINSHIP_MAX",
    "N_GE_THIRD",
    "RELATED_FRACTION",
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


def correlation(x, y, method):

    mask = np.isfinite(x) & np.isfinite(y)

    x = x[mask]
    y = y[mask]

    n = len(x)

    if n < 3 or x.nunique() < 2 or y.nunique() < 2:
        return n, np.nan

    return n, x.corr(y, method=method)


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--results", required=True, type=Path
    )

    parser.add_argument(
        "--sample-results", required=True, type=Path
    )

    parser.add_argument(
        "--relatedness-results", required=True, type=Path
    )

    parser.add_argument(
        "--outdir", required=True, type=Path
    )

    parser.add_argument(
        "--expected-n", required=True, type=int
    )

    parser.add_argument(
        "--expected-pcs", default=20, type=int
    )

    parser.add_argument(
        "--orthogonality-tolerance",
        default=1e-4,
        type=float,
    )

    args = parser.parse_args()

    require(
        2 <= args.expected_pcs < args.expected_n,
        "Invalid number of principal components",
    )

    require(
        args.orthogonality_tolerance > 0,
        "Invalid orthogonality tolerance",
    )

    args.outdir.mkdir(parents=True, exist_ok=True)

    structure = args.results / "05_07_structure"

    pcs = [
        f"PC{k}"
        for k in range(1, args.expected_pcs + 1)
    ]

    # -----------------------------------------------------
    # 1. Load and validate PCA
    # -----------------------------------------------------

    scores = read_table(
        structure / "pca.eigenvec"
    )

    validate_samples(
        scores, args.expected_n, "PCA"
    )

    require(
        [c for c in scores.columns if c.startswith("PC")]
        == pcs,
        "Unexpected PCA columns",
    )

    scores = numeric_columns(scores, pcs)

    matrix = scores[pcs].to_numpy(dtype=float)

    require(
        np.isfinite(matrix).all(),
        "Nonfinite PCA coordinates",
    )

    eigenvalues = np.loadtxt(
        structure / "pca.eigenval",
        ndmin=1,
    )

    require(
        eigenvalues.shape == (args.expected_pcs,),
        "Unexpected eigenvalue dimensions",
    )

    require(
        np.isfinite(eigenvalues).all(),
        "Nonfinite eigenvalues",
    )

    require(
        (eigenvalues > 0).all(),
        "Nonpositive retained eigenvalue",
    )

    require(
        (np.diff(eigenvalues) <= 0).all(),
        "Eigenvalues are not descending",
    )

    gram = matrix.T @ matrix

    deviation = np.abs(
        gram - np.eye(args.expected_pcs)
    )

    max_deviation = float(deviation.max())

    require(
        max_deviation <= args.orthogonality_tolerance,
        "PCA eigenvectors fail orthonormality check",
    )

    # -----------------------------------------------------
    # 2. Load sample QC and relatedness
    # -----------------------------------------------------

    qc = read_table(
        args.sample_results / "master_sample_qc.tsv"
    )

    relatedness = read_table(
        args.relatedness_results / "sample_relatedness.tsv"
    )

    validate_samples(
        qc, args.expected_n, "Sample QC"
    )

    validate_samples(
        relatedness, args.expected_n, "Relatedness"
    )

    require(
        set(scores["IID"])
        == set(qc["IID"])
        == set(relatedness["IID"]),
        "Sample sets differ between reporting modules",
    )

    qc_columns = [
        "F_MISS",
        "PANEL_HET_RATE",
        "PANEL_F",
    ]

    rel_columns = [
        "KINSHIP_MEDIAN",
        "KINSHIP_MAX",
        "N_GE_THIRD",
        "RELATED_FRACTION",
        "N_GE_REPEAT",
    ]

    qc = numeric_columns(qc, qc_columns)

    relatedness = numeric_columns(
        relatedness, rel_columns
    )

    integrated = scores.merge(
        qc[["IID", *qc_columns]],
        on="IID",
        validate="one_to_one",
    ).merge(
        relatedness[["IID", *rel_columns]],
        on="IID",
        validate="one_to_one",
    )

    # -----------------------------------------------------
    # 3. Eigenvalue reporting
    # -----------------------------------------------------

    retained_sum = eigenvalues.sum()

    eigenvalue_table = pd.DataFrame({
        "PC": pcs,
        "eigenvalue": eigenvalues,
        "retained_eigenvalue_fraction":
            eigenvalues / retained_sum,
        "cumulative_retained_fraction":
            np.cumsum(eigenvalues) / retained_sum,
        "squared_norm": np.diag(gram),
    })

    write_table(
        eigenvalue_table,
        args.outdir / "pca_eigenvalues.tsv",
    )

    # -----------------------------------------------------
    # 4. Sample contributions to each PC
    # -----------------------------------------------------

    squared = matrix ** 2

    contributions = (
        squared / squared.sum(axis=0)
    )

    contribution_table = pd.DataFrame(
        contributions,
        columns=pcs,
    )

    contribution_table.insert(
        0, "IID", scores["IID"].to_numpy()
    )

    write_table(
        contribution_table,
        args.outdir / "pca_sample_contributions.tsv",
    )

    repeat_mask = integrated["N_GE_REPEAT"].gt(0)

    repeat_ids = set(
        integrated.loc[repeat_mask, "IID"]
    )

    component_rows = []

    for index, pc in enumerate(pcs):

        values = contributions[:, index]

        ranked = np.sort(values)[::-1]

        largest_index = int(np.argmax(values))

        repeat_fraction = contribution_table.loc[
            contribution_table["IID"].isin(repeat_ids),
            pc,
        ].sum()

        component_rows.append({
            "PC": pc,
            "eigenvalue": eigenvalues[index],
            "largest_contributor":
                scores.iloc[largest_index]["IID"],
            "max_sample_contribution": ranked[0],
            "top4_contribution": ranked[:4].sum(),
            "top10_contribution": ranked[:10].sum(),
            "effective_contributing_samples":
                1 / np.sum(values ** 2),
            "repeat_candidate_contribution":
                repeat_fraction,
        })

    components = pd.DataFrame(component_rows)

    write_table(
        components,
        args.outdir / "pca_component_summary.tsv",
    )

    write_table(
        integrated,
        args.outdir / "pca_scores.tsv",
    )

    # -----------------------------------------------------
    # 5. Correlations with sample QC
    # -----------------------------------------------------

    correlation_rows = []

    for pc in pcs:

        for metric in QC_METRICS:

            for method in ("pearson", "spearman"):

                n, value = correlation(
                    integrated[pc],
                    integrated[metric],
                    method,
                )

                correlation_rows.append({
                    "PC": pc,
                    "metric": metric,
                    "method": method,
                    "n": n,
                    "correlation": value,
                })

    correlations = pd.DataFrame(correlation_rows)

    write_table(
        correlations,
        args.outdir / "pca_qc_correlations.tsv",
    )

    # -----------------------------------------------------
    # 6. Repeat-pair distances in PCA space
    # -----------------------------------------------------

    repeats = read_table(
        args.relatedness_results / "repeat_candidates.tsv"
    )

    indexed = scores.set_index("IID")

    repeat_rows = []

    for row in repeats.itertuples(index=False):

        a = indexed.loc[row.IID1, pcs].to_numpy(
            dtype=float
        )

        b = indexed.loc[row.IID2, pcs].to_numpy(
            dtype=float
        )

        delta = a - b

        repeat_rows.append({
            "IID1": row.IID1,
            "IID2": row.IID2,
            "distance_PC1_PC2":
                np.linalg.norm(delta[:2]),
            "distance_all_retained_PCs":
                np.linalg.norm(delta),
            "max_absolute_PC_difference":
                np.abs(delta).max(),
        })

    repeat_distances = pd.DataFrame(
        repeat_rows,
        columns=[
            "IID1",
            "IID2",
            "distance_PC1_PC2",
            "distance_all_retained_PCs",
            "max_absolute_PC_difference",
        ],
    )

    write_table(
        repeat_distances,
        args.outdir / "pca_repeat_distances.tsv",
    )

    validation = pd.DataFrame([
        {
            "metric": "sample_records",
            "value": str(len(scores)),
        },
        {
            "metric": "principal_components",
            "value": str(len(pcs)),
        },
        {
            "metric": "max_orthonormality_deviation",
            "value": str(max_deviation),
        },
        {
            "metric": "orthonormality_tolerance",
            "value": str(args.orthogonality_tolerance),
        },
    ])

    write_table(
        validation,
        args.outdir / "pca_validation.tsv",
    )

    # -----------------------------------------------------
    # 7. Eigenvalue scree plot
    # -----------------------------------------------------

    fig, ax = plt.subplots(figsize=(8, 5))

    ax.plot(
        range(1, len(pcs) + 1),
        eigenvalues,
        marker="o",
    )

    ax.set_xlabel("Principal component")
    ax.set_ylabel("Eigenvalue")
    ax.set_title("PCA eigenvalue spectrum")

    save_figure(
        fig, args.outdir / "pca_scree"
    )

    # -----------------------------------------------------
    # 8. PCA scatter plots
    # -----------------------------------------------------

    for x, y in [
        ("PC1", "PC2"),
        ("PC3", "PC4"),
        ("PC5", "PC6"),
    ]:

        if x not in pcs or y not in pcs:
            continue

        fig, ax = plt.subplots(figsize=(7, 6))

        ax.scatter(
            integrated.loc[~repeat_mask, x],
            integrated.loc[~repeat_mask, y],
            s=20,
            alpha=0.65,
            label="Other samples",
        )

        if repeat_mask.any():

            ax.scatter(
                integrated.loc[repeat_mask, x],
                integrated.loc[repeat_mask, y],
                s=48,
                facecolors="none",
                edgecolors="#C45345",
                label="Repeat candidates",
            )

        ax.set_xlabel(x)
        ax.set_ylabel(y)
        ax.set_title(f"{x} versus {y}")
        ax.legend()

        save_figure(
            fig,
            args.outdir / f"pca_{x.lower()}_{y.lower()}",
        )

    # -----------------------------------------------------
    # 9. Concentration of principal components
    # -----------------------------------------------------

    fig, ax = plt.subplots(figsize=(9, 5))

    ax.plot(
        range(1, len(pcs) + 1),
        components["top4_contribution"],
        marker="o",
        label="Top four samples",
    )

    ax.plot(
        range(1, len(pcs) + 1),
        components["repeat_candidate_contribution"],
        marker="s",
        label="Repeat candidate samples",
    )

    ax.set_ylim(0, 1.05)
    ax.set_xlabel("Principal component")
    ax.set_ylabel("Squared-coordinate contribution")
    ax.legend()

    save_figure(
        fig,
        args.outdir / "pca_component_concentration",
    )

    fig, ax = plt.subplots(figsize=(8, 5))

    ax.bar(
        range(1, len(pcs) + 1),
        components["effective_contributing_samples"],
    )

    ax.set_xlabel("Principal component")
    ax.set_ylabel("Effective contributing samples")

    save_figure(
        fig,
        args.outdir / "pca_effective_contributors",
    )

    # -----------------------------------------------------
    # 10. PCA and QC correlation heatmaps
    # -----------------------------------------------------

    for method in ("pearson", "spearman"):

        heatmap = correlations.loc[
            correlations["method"].eq(method)
        ].pivot(
            index="metric",
            columns="PC",
            values="correlation",
        ).reindex(
            index=QC_METRICS,
            columns=pcs,
        )

        fig, ax = plt.subplots(figsize=(12, 5))

        image = ax.imshow(
            heatmap.to_numpy(dtype=float),
            cmap="coolwarm",
            vmin=-1,
            vmax=1,
            aspect="auto",
        )

        ax.set_xticks(
            range(len(pcs)),
            labels=pcs,
            rotation=90,
        )

        ax.set_yticks(
            range(len(QC_METRICS)),
            labels=QC_METRICS,
        )

        fig.colorbar(
            image,
            ax=ax,
            label=f"{method.capitalize()} correlation",
        )

        ax.set_title(
            f"PCA and sample QC: {method.capitalize()}"
        )

        save_figure(
            fig,
            args.outdir / f"pca_qc_{method}_heatmap",
        )

    print(f"Sample records: {len(scores)}")
    print(f"Principal components: {len(pcs)}")
    print(f"Maximum orthonormality deviation: {max_deviation:.8g}")
    print(f"Repeat candidate pairs: {len(repeat_distances)}")

    print("\nPrincipal component summary:")

    print(
        components.head(10).to_string(index=False)
    )

    print("\nRepeat-pair PCA distances:")

    print(
        repeat_distances.to_string(index=False)
    )

    print(f"\nResults written to: {args.outdir}")


if __name__ == "__main__":
    main()

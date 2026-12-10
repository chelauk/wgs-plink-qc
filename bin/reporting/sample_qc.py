#!/usr/bin/env python3
"""Genome-wide sample quality characterisation."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import (
    sample_table,
    numeric_columns,
    merge_samples,
    safe_ratio,
    robust_zscore,
    histogram,
    save_figure,
)


METRICS = {
    "F_MISS": "Missing genotype fraction",
    "SNP_BURDEN": "Non-reference SNP genotype count",
    "HET_SNP_CT": "Heterozygous SNP genotype count",
    "HOM_ALT_SNP_CT": "Homozygous alternate SNP count",
    "DIPLOID_NONSNP_NONSYMBOLIC_CT": "Non-SNP non-symbolic count",
    "DIPLOID_SINGLETON_CT": "Diploid singleton count",
    "TITV": "Transition/transversion ratio",
    "PANEL_HET_RATE": "Observed panel heterozygosity",
    "PANEL_F": "Panel inbreeding coefficient",
}


def main():
    parser = argparse.ArgumentParser(
        description="Generate sample-level WGS QC reports"
    )

    parser.add_argument("--results", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--expected-n", type=int, required=True)
    parser.add_argument("--z-threshold", type=float, default=3.5)

    args = parser.parse_args()

    if not np.isfinite(args.z_threshold) or args.z_threshold <= 0:
        parser.error("--z-threshold must be finite and positive")

    args.outdir.mkdir(parents=True, exist_ok=True)

    # ---------------------------------------------------------
    # 1. Load genome-wide missingness
    # ---------------------------------------------------------

    missing = sample_table(
        args.results / "08_report/sample_missingness.tsv"
    )

    missing = numeric_columns(
        missing,
        ["MISSING_CT", "OBS_CT", "F_MISS"],
    )

    if (
        missing[["MISSING_CT", "OBS_CT"]].isna().any().any()
        or (missing["MISSING_CT"] < 0).any()
        or (missing["OBS_CT"] <= 0).any()
        or (missing["MISSING_CT"] > missing["OBS_CT"]).any()
    ):
        raise ValueError("Invalid missingness counts")

    missing["F_MISS"] = safe_ratio(
        missing["MISSING_CT"],
        missing["OBS_CT"],
    )

    # ---------------------------------------------------------
    # 2. Load genome-wide sample counts
    # ---------------------------------------------------------

    counts = sample_table(
        args.results / "08_report/sample_counts.tsv"
    )

    count_columns = [
        column for column in counts.columns
        if column.endswith("_CT")
    ]

    counts = numeric_columns(counts, count_columns)

    if (
        not np.isfinite(counts[count_columns]).all().all()
        or (counts[count_columns] < 0).any().any()
    ):
        raise ValueError("Invalid sample counts")

    counts["SNP_BURDEN"] = (
        counts["HOM_ALT_SNP_CT"]
        + counts["HET_SNP_CT"]
    )

    counts["TITV"] = safe_ratio(
        counts["DIPLOID_TRANSITION_CT"],
        counts["DIPLOID_TRANSVERSION_CT"],
    )

    # ---------------------------------------------------------
    # 3. Load LD-pruned panel heterozygosity
    # ---------------------------------------------------------

    het = sample_table(
        args.results / "05_07_structure/het.het"
    )

    het = numeric_columns(
        het,
        ["O(HOM)", "E(HOM)", "OBS_CT", "F"],
    )

    het = het.rename(columns={
        "O(HOM)": "PANEL_O_HOM",
        "E(HOM)": "PANEL_E_HOM",
        "OBS_CT": "PANEL_OBS_CT",
        "F": "PANEL_F",
    })

    het["PANEL_HET_CT"] = (
        het["PANEL_OBS_CT"] - het["PANEL_O_HOM"]
    )

    het["PANEL_HET_RATE"] = safe_ratio(
        het["PANEL_HET_CT"],
        het["PANEL_OBS_CT"],
    )

    het["PANEL_EXPECTED_HET_RATE"] = safe_ratio(
        het["PANEL_OBS_CT"] - het["PANEL_E_HOM"],
        het["PANEL_OBS_CT"],
    )

    # ---------------------------------------------------------
    # 4. Construct master sample QC table
    # ---------------------------------------------------------

    master = merge_samples(missing, counts)
    master = merge_samples(master, het)

    if len(master) != args.expected_n:
        raise ValueError(
            f"Expected {args.expected_n} sample records; "
            f"observed {len(master)}"
        )

    # ---------------------------------------------------------
    # 5. Descriptive statistics and exploratory outlier flags
    # ---------------------------------------------------------

    summary = []
    outliers = []

    for metric, description in METRICS.items():
        values = master[metric].astype(float)
        finite = values[np.isfinite(values)]

        scores, median, mad = robust_zscore(values)

        master[f"RZ_{metric}"] = scores

        flags = pd.Series(
            "",
            index=master.index,
            dtype=str,
        )

        flags.loc[~np.isfinite(values)] = "UNDEFINED"

        if pd.notna(mad) and mad > 0:
            flags.loc[
                scores > args.z_threshold
            ] = "HIGH"

            flags.loc[
                scores < -args.z_threshold
            ] = "LOW"

            method = "ROBUST_Z"

        elif pd.notna(mad) and mad == 0:
            flags.loc[
                np.isfinite(values) & (values != median)
            ] = "ZERO_MAD_DEVIATION"

            method = "ZERO_MAD"

        else:
            method = "UNDEFINED"

        master[f"FLAG_{metric}"] = flags

        for idx in master.index[flags.ne("")]:
            outliers.append({
                "FID": master.loc[idx, "FID"],
                "IID": master.loc[idx, "IID"],
                "SID": master.loc[idx, "SID"],
                "metric": metric,
                "value": values.loc[idx],
                "median": median,
                "MAD": mad,
                "robust_z": scores.loc[idx],
                "flag": flags.loc[idx],
            })

        summary.append({
            "metric": metric,
            "description": description,
            "n_total": len(values),
            "n_finite": len(finite),
            "n_undefined": len(values) - len(finite),
            "mean": finite.mean(),
            "sd": finite.std(),
            "median": median,
            "MAD": mad,
            "min": finite.min(),
            "q01": finite.quantile(0.01),
            "q05": finite.quantile(0.05),
            "q25": finite.quantile(0.25),
            "q75": finite.quantile(0.75),
            "q95": finite.quantile(0.95),
            "q99": finite.quantile(0.99),
            "max": finite.max(),
            "flag_method": method,
            "z_threshold": args.z_threshold,
            "n_high": int(flags.eq("HIGH").sum()),
            "n_low": int(flags.eq("LOW").sum()),
            "n_zero_mad_deviation": int(
                flags.eq("ZERO_MAD_DEVIATION").sum()
            ),
        })

    flag_columns = [
        f"FLAG_{metric}" for metric in METRICS
    ]

    master["N_ROBUST_OUTLIER_FLAGS"] = (
        master[flag_columns].isin(["HIGH", "LOW"]).sum(axis=1)
    )

    master["N_ZERO_MAD_FLAGS"] = (
        master[flag_columns].eq("ZERO_MAD_DEVIATION").sum(axis=1)
    )

    master["N_UNDEFINED_METRICS"] = (
        master[flag_columns].eq("UNDEFINED").sum(axis=1)
    )

    # ---------------------------------------------------------
    # 6. Write machine-readable outputs
    # ---------------------------------------------------------

    keys = ["FID", "IID", "SID"]

    master = master[
        keys + [c for c in master.columns if c not in keys]
    ].sort_values(keys)

    master.to_csv(
        args.outdir / "master_sample_qc.tsv",
        sep="\t",
        index=False,
        na_rep="NA",
    )

    pd.DataFrame(summary).to_csv(
        args.outdir / "sample_qc_summary.tsv",
        sep="\t",
        index=False,
        na_rep="NA",
    )

    pd.DataFrame(
        outliers,
        columns=[
            "FID", "IID", "SID", "metric", "value",
            "median", "MAD", "robust_z", "flag",
        ],
    ).to_csv(
        args.outdir / "sample_qc_outliers.tsv",
        sep="\t",
        index=False,
        na_rep="NA",
    )

    # ---------------------------------------------------------
    # 7. Generate figures
    # ---------------------------------------------------------

    for metric, description in METRICS.items():
        histogram(
            master[metric],
            xlabel=description,
            title=description,
            prefix=args.outdir / metric.lower(),
        )

    fig, ax = plt.subplots(figsize=(7, 5))

    ax.scatter(
        master["F_MISS"],
        master["PANEL_F"],
        alpha=0.65,
        s=22,
        color="#4C78A8",
    )

    flagged = (
        master["FLAG_F_MISS"].isin(
            ["HIGH", "LOW", "ZERO_MAD_DEVIATION"]
        )
        | master["FLAG_PANEL_F"].isin(
            ["HIGH", "LOW", "ZERO_MAD_DEVIATION"]
        )
    )

    ax.scatter(
        master.loc[flagged, "F_MISS"],
        master.loc[flagged, "PANEL_F"],
        color="#D1495B",
        s=28,
        label="Exploratory flag",
    )

    ax.axhline(0, color="grey", linestyle="--", linewidth=1)

    ax.set_xlabel("Genome-wide missing genotype fraction")
    ax.set_ylabel("LD-pruned panel F coefficient")
    ax.set_title("Missingness versus inbreeding coefficient")

    if flagged.any():
        ax.legend()

    save_figure(
        fig,
        args.outdir / "missingness_vs_heterozygosity",
    )

    print(f"Sample records: {len(master)}")
    print(f"Metrics evaluated: {len(METRICS)}")
    print(
        "Samples with robust outlier flags:",
        int(master["N_ROBUST_OUTLIER_FLAGS"].gt(0).sum()),
    )
    print(
        "Samples with zero-MAD deviations:",
        int(master["N_ZERO_MAD_FLAGS"].gt(0).sum()),
    )
    print(
        "Samples with undefined metrics:",
        int(master["N_UNDEFINED_METRICS"].gt(0).sum()),
    )
    print(f"Results written to: {args.outdir}")


if __name__ == "__main__":
    main()

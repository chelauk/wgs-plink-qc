"""Shared utilities for WGS scientific reporting."""

from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_table(path):
    """Read tab-separated or whitespace-delimited tables."""
    path = Path(path)

    with path.open() as handle:
        header = handle.readline().rstrip("\r\n")

    if not header:
        raise ValueError(f"Empty table: {path}")

    sep = "\t" if "\t" in header else r"\s+"

    df = pd.read_csv(
        path,
        sep=sep,
        dtype=str,
        keep_default_na=False,
    )

    df.columns = df.columns.str.lstrip("#")

    return df


def sample_table(path):
    """Read a table and validate its sample identifiers."""
    df = read_table(path)

    if "IID" not in df.columns:
        raise ValueError(f"Missing IID column: {path}")

    for column in ("FID", "SID"):
        if column not in df.columns:
            df[column] = ""

    keys = ["FID", "IID", "SID"]

    if df["IID"].str.strip().eq("").any():
        raise ValueError(f"Empty sample identifier: {path}")

    if df.duplicated(keys).any():
        raise ValueError(f"Duplicate sample identifiers: {path}")

    return df


def numeric_columns(df, columns):
    """Convert specified columns to numeric values."""
    df = df.copy()

    for column in columns:
        if column not in df.columns:
            raise ValueError(f"Missing column: {column}")

        values = df[column].replace(
            ["", "NA", "NaN", "nan", "."],
            np.nan,
        )

        df[column] = pd.to_numeric(values, errors="raise")

    return df


def merge_samples(left, right):
    """Strict one-to-one sample merge."""
    keys = ["FID", "IID", "SID"]

    result = left.merge(
        right,
        on=keys,
        how="outer",
        validate="one_to_one",
        indicator=True,
    )

    if not result["_merge"].eq("both").all():
        counts = result["_merge"].value_counts().to_dict()
        raise ValueError(f"Inconsistent sample sets: {counts}")

    return result.drop(columns="_merge")


def safe_ratio(numerator, denominator):
    """Return NaN when the denominator is zero."""
    return numerator.div(denominator.where(denominator != 0))


def robust_zscore(values):
    """Median/MAD-based robust Z-score."""
    values = values.astype(float)
    values = values.where(np.isfinite(values))

    median = values.median()
    mad = (values - median).abs().median()

    scores = pd.Series(
        np.nan,
        index=values.index,
        dtype=float,
    )

    if pd.notna(mad) and mad > 0:
        scores = 0.67448975 * (values - median) / mad

    return scores, median, mad


def save_figure(fig, prefix):
    """Save raster and vector versions of a figure."""
    fig.tight_layout()
    fig.savefig(f"{prefix}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{prefix}.svg", bbox_inches="tight")
    plt.close(fig)


def histogram(values, xlabel, title, prefix):
    """Generate a histogram of finite observations."""
    values = values[np.isfinite(values)]

    fig, ax = plt.subplots(figsize=(7, 4.5))

    if len(values):
        ax.hist(
            values,
            bins=40 if values.nunique() > 1 else 1,
            color="#4C78A8",
            edgecolor="white",
        )

        ax.axvline(
            values.median(),
            color="#D1495B",
            linestyle="--",
            label="Median",
        )

        ax.legend()
    else:
        ax.text(
            0.5, 0.5, "No finite observations",
            ha="center", va="center",
            transform=ax.transAxes,
        )

    ax.set_xlabel(xlabel)
    ax.set_ylabel("Sample records")
    ax.set_title(title)

    save_figure(fig, prefix)

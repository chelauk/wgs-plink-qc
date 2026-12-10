#!/usr/bin/env python3
"""Streaming autosomal variant QC and genetic diversity reporting."""

import argparse
import math
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

from common import read_table, save_figure

import matplotlib.pyplot as plt


BASES = set("ACGT")

CLASSES = [
    "biallelic_acgt_snps",
    "biallelic_insertions",
    "biallelic_deletions",
    "biallelic_mnv",
    "multiallelic_records",
    "other_records",
]

MAF_EDGES = np.linspace(0, 0.5, 51)
MISS_EDGES = np.linspace(0, 1, 101)
HWE_EDGES = np.arange(0, 51, dtype=float)


def stream_table(path, required):
    """Stream PLINK2 records, skipping metadata lines."""

    with Path(path).open() as handle:
        header = None

        for line in handle:
            if line.startswith("##"):
                continue

            header = line.strip().split()
            header[0] = header[0].lstrip("#")
            break

        if header is None:
            raise ValueError(f"No header: {path}")

        if len(header) != len(set(header)):
            raise ValueError(f"Duplicate columns: {path}")

        missing = set(required) - set(header)

        if missing:
            raise ValueError(
                f"Missing columns in {path}: {sorted(missing)}"
            )

        indices = [header.index(c) for c in required]

        for line_number, line in enumerate(handle, 2):
            fields = line.split()

            if len(fields) != len(header):
                raise ValueError(
                    f"Malformed record in {path}, "
                    f"data line {line_number}"
                )

            yield tuple(fields[i] for i in indices)


def classify(ref, alt):
    """Mutually exclusive variant-record classification."""

    ref = ref.upper()
    alt = alt.upper()

    if "," in alt:
        return "multiallelic_records"

    if (
        len(ref) == len(alt) == 1
        and ref in BASES
        and alt in BASES
        and ref != alt
    ):
        return "biallelic_acgt_snps"

    if (
        ref and alt
        and set(ref) <= BASES
        and set(alt) <= BASES
        and ref != alt
    ):
        if len(alt) > len(ref):
            return "biallelic_insertions"

        if len(ref) > len(alt):
            return "biallelic_deletions"

        if len(ref) > 1:
            return "biallelic_mnv"

    return "other_records"


def check_chromosome(observed, expected):
    if observed.removeprefix("chr") != str(expected):
        raise ValueError(
            f"Expected chromosome {expected}, observed {observed}"
        )


def add_histogram(counts, edges, value):
    """Fixed-bin histogram with inclusive final endpoint."""

    if not math.isfinite(value):
        raise ValueError(f"Nonfinite histogram value: {value}")

    if value < edges[0] or value > edges[-1]:
        raise ValueError(f"Histogram value out of range: {value}")

    index = np.searchsorted(edges, value, side="right") - 1
    index = min(int(index), len(counts) - 1)

    counts[index] += 1


def write_spectrum(path, edges, counts):
    pd.DataFrame({
        "bin_lower": edges[:-1],
        "bin_upper": edges[1:],
        "records": counts,
    }).to_csv(path, sep="\t", index=False)


def plot_spectrum(edges, counts, xlabel, title, prefix):
    fig, ax = plt.subplots(figsize=(7, 4.5))

    ax.bar(
        edges[:-1],
        counts,
        width=np.diff(edges),
        align="edge",
        color="#4C78A8",
        edgecolor="white",
        linewidth=0.3,
    )

    ax.set_xlabel(xlabel)
    ax.set_ylabel("Variant records")
    ax.set_title(title)

    save_figure(fig, prefix)


def process_chromosome(
    results, chrom, expected, expected_n,
    maf_hist, mac_counts, miss_hist, hwe_hist,
):
    qc = (
        results / "02_03_chromosome_qc"
        / f"chr{chrom}.qc"
    )

    row = Counter()
    row["chromosome"] = chrom

    # ---------------------------------------------------------
    # 1. Full input variant composition
    # ---------------------------------------------------------

    pvar = results / "plink" / f"chr{chrom}.pvar"

    for chromosome, ref, alt in stream_table(
        pvar, ["CHROM", "REF", "ALT"]
    ):
        check_chromosome(chromosome, chrom)

        row["records"] += 1
        row[classify(ref, alt)] += 1

    for category in CLASSES:
        row[category] += 0

    for field in (
        "records",
        "biallelic_acgt_snps",
        "multiallelic_records",
    ):
        if row[field] != int(expected[field]):
            raise ValueError(
                f"Chromosome {chrom}: "
                f"inventory mismatch for {field}"
            )

    # ---------------------------------------------------------
    # 2. Allele counts and biallelic SNP diversity
    # ---------------------------------------------------------

    for chromosome, ref, alt, alt_ct, obs_ct in stream_table(
        qc / "freq.acount",
        ["CHROM", "REF", "ALT", "ALT_CTS", "OBS_CT"],
    ):
        check_chromosome(chromosome, chrom)

        row["frequency_records"] += 1

        if classify(ref, alt) != "biallelic_acgt_snps":
            continue

        row["snp_frequency_records"] += 1

        obs = int(obs_ct)

        if obs < 0 or obs > 2 * expected_n:
            raise ValueError(
                f"Invalid allele observation count on chr{chrom}"
            )

        if obs == 0:
            row["snps_no_observed_alleles"] += 1
            continue

        ac = int(alt_ct)

        if not 0 <= ac <= obs:
            raise ValueError(
                f"Invalid alternate allele count on chr{chrom}"
            )

        mac = min(ac, obs - ac)
        maf = mac / obs

        row["snps_with_observed_alleles"] += 1

        mac_counts[mac] += 1

        if mac == 0:
            row["monomorphic_snps"] += 1
        else:
            row["polymorphic_snps"] += 1
            add_histogram(maf_hist, MAF_EDGES, maf)

        if mac == 1:
            row["singleton_snps"] += 1

        if mac == 2:
            row["doubleton_snps"] += 1

        if 0 < maf < 0.01:
            row["snps_maf_lt_001"] += 1

        if 0 < maf < 0.05:
            row["snps_maf_lt_005"] += 1

        if maf >= 0.05:
            row["snps_maf_ge_005"] += 1

    # ---------------------------------------------------------
    # 3. Variant missingness
    # ---------------------------------------------------------

    for chromosome, missing_ct, obs_ct in stream_table(
        qc / "missing.vmiss",
        ["CHROM", "MISSING_CT", "OBS_CT"],
    ):
        check_chromosome(chromosome, chrom)

        missing = int(missing_ct)
        obs = int(obs_ct)

        if obs != expected_n or not 0 <= missing <= obs:
            raise ValueError(
                f"Invalid genotype counts on chr{chrom}"
            )

        fraction = missing / obs

        row["missingness_records"] += 1
        row["missing_genotypes"] += missing
        row["genotype_observations"] += obs

        add_histogram(miss_hist, MISS_EDGES, fraction)

        if fraction == 0:
            row["variants_no_missingness"] += 1

        if fraction > 0.01:
            row["variants_missing_gt_001"] += 1

        if fraction > 0.05:
            row["variants_missing_gt_005"] += 1

        if fraction > 0.10:
            row["variants_missing_gt_010"] += 1

        if fraction == 1:
            row["variants_all_missing"] += 1

    # ---------------------------------------------------------
    # 4. Hardy-Weinberg equilibrium
    # ---------------------------------------------------------

    for chromosome, p_value in stream_table(
        qc / "hwe.hardy", ["CHROM", "P"]
    ):
        check_chromosome(chromosome, chrom)

        row["hwe_records"] += 1

        if p_value.upper() in ("NA", "NAN", "."):
            row["hwe_undefined"] += 1
            continue

        p = float(p_value)

        if not math.isfinite(p) or not 0 <= p <= 1:
            raise ValueError(
                f"Invalid HWE p-value on chr{chrom}"
            )

        row["hwe_defined"] += 1

        if p == 0:
            row["hwe_zero_p"] += 1

        for threshold, field in (
            (1e-4, "hwe_p_lt_1e4"),
            (1e-6, "hwe_p_lt_1e6"),
            (1e-10, "hwe_p_lt_1e10"),
        ):
            if p < threshold:
                row[field] += 1

        # Values with -log10(P) >= 50, including zero P,
        # are grouped into the final histogram bin.
        transformed = 50 if p == 0 else min(-math.log10(p), 50)

        add_histogram(hwe_hist, HWE_EDGES, transformed)

    # ---------------------------------------------------------
    # 5. Chromosome-level consistency checks
    # ---------------------------------------------------------

    for field in ("frequency_records", "missingness_records"):
        if row[field] != row["records"]:
            raise ValueError(
                f"Chromosome {chrom}: {field} count mismatch"
            )

    if row["snp_frequency_records"] != row["biallelic_acgt_snps"]:
        raise ValueError(
            f"Chromosome {chrom}: SNP frequency count mismatch"
        )

    if row["hwe_records"] != row["biallelic_acgt_snps"]:
        raise ValueError(
            f"Chromosome {chrom}: HWE record count mismatch"
        )

    if sum(row[c] for c in CLASSES) != row["records"]:
        raise ValueError(
            f"Chromosome {chrom}: classification count mismatch"
        )

    return row


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("--results", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--expected-n", required=True, type=int)

    args = parser.parse_args()

    if args.expected_n <= 0:
        parser.error("--expected-n must be positive")

    args.outdir.mkdir(parents=True, exist_ok=True)

    inventory = read_table(
        args.results / "01_inventory/inventory.tsv"
    )

    inventory["chromosome"] = inventory["chromosome"].astype(int)

    if sorted(inventory["chromosome"]) != list(range(1, 23)):
        raise ValueError("Expected exactly 22 autosomes")

    inventory = inventory.set_index("chromosome")

    maf_hist = np.zeros(len(MAF_EDGES) - 1, dtype=np.int64)
    miss_hist = np.zeros(len(MISS_EDGES) - 1, dtype=np.int64)
    hwe_hist = np.zeros(len(HWE_EDGES) - 1, dtype=np.int64)
    mac_counts = Counter()

    rows = []

    for chrom in range(1, 23):
        print(f"Processing chromosome {chrom}", flush=True)

        row = process_chromosome(
            args.results,
            chrom,
            inventory.loc[chrom],
            args.expected_n,
            maf_hist,
            mac_counts,
            miss_hist,
            hwe_hist,
        )

        rows.append(dict(row))

    # ---------------------------------------------------------
    # 6. Aggregate chromosome and genome-wide statistics
    # ---------------------------------------------------------

    df = pd.DataFrame(rows).fillna(0).astype("int64")

    zero_possible = [
        "snps_no_observed_alleles",
        "monomorphic_snps",
        "polymorphic_snps",
        "singleton_snps",
        "doubleton_snps",
        "snps_with_observed_alleles",
        "snps_maf_lt_001",
        "snps_maf_lt_005",
        "snps_maf_ge_005",
        "variants_no_missingness",
        "variants_missing_gt_001",
        "variants_missing_gt_005",
        "variants_missing_gt_010",
        "variants_all_missing",
        "hwe_undefined",
        "hwe_defined",
        "hwe_zero_p",
        "hwe_p_lt_1e4",
        "hwe_p_lt_1e6",
        "hwe_p_lt_1e10",
    ]

    for column in zero_possible:
        if column not in df:
            df[column] = 0

    totals = df.drop(columns="chromosome").sum().to_dict()

    if maf_hist.sum() != totals["polymorphic_snps"]:
        raise ValueError("MAF histogram count mismatch")

    if sum(mac_counts.values()) != totals["snps_with_observed_alleles"]:
        raise ValueError("MAC spectrum count mismatch")

    if miss_hist.sum() != totals["records"]:
        raise ValueError("Missingness histogram count mismatch")

    if hwe_hist.sum() != totals["hwe_defined"]:
        raise ValueError("HWE histogram count mismatch")

    df["mean_missing_fraction"] = (
        df["missing_genotypes"] / df["genotype_observations"]
    )

    totals["mean_missing_fraction"] = (
        totals["missing_genotypes"]
        / totals["genotype_observations"]
    )

    df.to_csv(
        args.outdir / "chromosome_variant_summary.tsv",
        sep="\t",
        index=False,
    )

    pd.DataFrame(
        [(k, str(v)) for k, v in totals.items()],
        columns=["metric", "value"],
    ).to_csv(
        args.outdir / "genome_variant_summary.tsv",
        sep="\t",
        index=False,
    )

    write_spectrum(
        args.outdir / "maf_spectrum.tsv",
        MAF_EDGES,
        maf_hist,
    )

    write_spectrum(
        args.outdir / "variant_missingness_spectrum.tsv",
        MISS_EDGES,
        miss_hist,
    )

    write_spectrum(
        args.outdir / "hwe_spectrum.tsv",
        HWE_EDGES,
        hwe_hist,
    )

    mac_df = pd.DataFrame({
        "MAC": range(args.expected_n + 1),
        "records": [
            mac_counts[i]
            for i in range(args.expected_n + 1)
        ],
    })

    mac_df.to_csv(
        args.outdir / "mac_spectrum.tsv",
        sep="\t",
        index=False,
    )

    # ---------------------------------------------------------
    # 7. LD-pruned panel chromosome composition
    # ---------------------------------------------------------

    panel_counts = Counter()

    for chromosome, ref, alt in stream_table(
        args.results / "04_panel/panel.pvar",
        ["CHROM", "REF", "ALT"],
    ):
        chrom = int(chromosome.removeprefix("chr"))

        if chrom not in range(1, 23):
            raise ValueError("Non-autosomal panel marker")

        if classify(ref, alt) != "biallelic_acgt_snps":
            raise ValueError("Unexpected panel variant type")

        panel_counts[chrom] += 1

    panel = pd.DataFrame({
        "chromosome": range(1, 23),
        "panel_markers": [
            panel_counts[c] for c in range(1, 23)
        ],
    })

    panel.to_csv(
        args.outdir / "panel_chromosome_summary.tsv",
        sep="\t",
        index=False,
    )

    # ---------------------------------------------------------
    # 8. Scientific figures
    # ---------------------------------------------------------

    fig, ax = plt.subplots(figsize=(11, 5))

    bottom = np.zeros(22)

    for category in CLASSES:
        values = df[category].to_numpy()

        ax.bar(
            df["chromosome"],
            values,
            bottom=bottom,
            label=category.replace("_", " "),
        )

        bottom += values

    ax.set_xticks(range(1, 23))
    ax.set_xlabel("Autosome")
    ax.set_ylabel("Variant records")
    ax.set_title("Autosomal variant composition")
    ax.legend(fontsize=8)

    save_figure(fig, args.outdir / "variant_composition")

    plot_spectrum(
        MAF_EDGES,
        maf_hist,
        "Minor allele frequency",
        "Polymorphic biallelic SNP frequency spectrum",
        args.outdir / "maf_spectrum",
    )

    plot_spectrum(
        MISS_EDGES,
        miss_hist,
        "Missing genotype fraction",
        "Variant missingness",
        args.outdir / "variant_missingness_spectrum",
    )

    plot_spectrum(
        HWE_EDGES,
        hwe_hist,
        "-log10(HWE P); final bin includes values >= 50",
        "Biallelic SNP Hardy-Weinberg equilibrium",
        args.outdir / "hwe_spectrum",
    )

    fig, ax = plt.subplots(figsize=(8, 4.5))

    rare = mac_df.query("1 <= MAC <= 20")

    ax.bar(rare["MAC"], rare["records"], color="#4C78A8")
    ax.set_xlabel("Minor allele count")
    ax.set_ylabel("Biallelic SNP records")
    ax.set_title("Low minor allele count spectrum")
    ax.set_xticks(range(1, 21))

    save_figure(fig, args.outdir / "rare_mac_spectrum")

    fig, ax = plt.subplots(figsize=(10, 4.5))

    ax.bar(
        df["chromosome"],
        df["mean_missing_fraction"],
        color="#4C78A8",
    )

    ax.set_xticks(range(1, 23))
    ax.set_xlabel("Autosome")
    ax.set_ylabel("Mean missing genotype fraction")
    ax.set_title("Missingness by chromosome")

    save_figure(fig, args.outdir / "chromosome_missingness")

    fig, ax = plt.subplots(figsize=(10, 4.5))

    ax.bar(
        panel["chromosome"],
        panel["panel_markers"],
        color="#4C78A8",
    )

    ax.set_xticks(range(1, 23))
    ax.set_xlabel("Autosome")
    ax.set_ylabel("LD-pruned SNP markers")
    ax.set_title("Analytical panel composition")

    save_figure(fig, args.outdir / "panel_composition")

    print(f"Total variant records: {totals['records']}")
    print(f"Biallelic SNPs: {totals['biallelic_acgt_snps']}")
    print(f"Multiallelic records: {totals['multiallelic_records']}")
    print(f"Singleton SNPs: {totals['singleton_snps']}")
    print(f"Doubleton SNPs: {totals['doubleton_snps']}")
    print(f"HWE records: {totals['hwe_records']}")
    print(f"Panel markers: {sum(panel_counts.values())}")
    print(f"Results written to: {args.outdir}")


if __name__ == "__main__":
    main()

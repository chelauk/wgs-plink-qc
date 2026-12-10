#!/usr/bin/env python3
"""Regression tests for synthetic variant QC reporting."""

import argparse
import csv
import math
from pathlib import Path


parser = argparse.ArgumentParser()

parser.add_argument(
    "--results", required=True, type=Path
)

parser.add_argument(
    "--sample-results", required=True, type=Path
)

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


def read_tsv(path):
    with path.open() as handle:
        return list(
            csv.DictReader(handle, delimiter="\t")
        )


# ---------------------------------------------------------
# 1. Output files
# ---------------------------------------------------------

tables = [
    "chromosome_variant_summary.tsv",
    "genome_variant_summary.tsv",
    "maf_spectrum.tsv",
    "mac_spectrum.tsv",
    "variant_missingness_spectrum.tsv",
    "hwe_spectrum.tsv",
    "panel_chromosome_summary.tsv",
]

figures = [
    "variant_composition",
    "maf_spectrum",
    "variant_missingness_spectrum",
    "hwe_spectrum",
    "rare_mac_spectrum",
    "chromosome_missingness",
    "panel_composition",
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
# 2. Genome-wide totals
# ---------------------------------------------------------

summary = {
    row["metric"]: float(row["value"])
    for row in read_tsv(
        args.results / "genome_variant_summary.tsv"
    )
}

expected = {
    "records": 44220,
    "biallelic_acgt_snps": 44000,
    "biallelic_insertions": 110,
    "biallelic_deletions": 0,
    "biallelic_mnv": 0,
    "multiallelic_records": 110,
    "other_records": 0,
    "frequency_records": 44220,
    "snp_frequency_records": 44000,
    "missingness_records": 44220,
    "genotype_observations": 4422000,
    "missing_genotypes": 6633,
    "hwe_records": 44000,
    "hwe_defined": 44000,
    "hwe_undefined": 0,
    "singleton_snps": 0,
    "doubleton_snps": 0,
    "monomorphic_snps": 0,
    "snps_no_observed_alleles": 0,
    "polymorphic_snps": 44000,
}

for metric, value in expected.items():
    check(
        summary[metric] == value,
        f"{metric}: {value}",
    )

check(
    math.isclose(
        summary["mean_missing_fraction"],
        0.0015,
        rel_tol=1e-10,
    ),
    "Genome-wide missingness: 0.0015",
)


# ---------------------------------------------------------
# 3. Chromosome-level consistency
# ---------------------------------------------------------

chromosomes = read_tsv(
    args.results / "chromosome_variant_summary.tsv"
)

check(
    sorted(int(row["chromosome"]) for row in chromosomes)
    == list(range(1, 23)),
    "Exactly 22 autosomes",
)

check(
    all(int(row["records"]) == 2010 for row in chromosomes),
    "2,010 variant records per chromosome",
)

check(
    all(
        int(row["biallelic_acgt_snps"]) == 2000
        for row in chromosomes
    ),
    "2,000 biallelic SNPs per chromosome",
)

classes = [
    "biallelic_acgt_snps",
    "biallelic_insertions",
    "biallelic_deletions",
    "biallelic_mnv",
    "multiallelic_records",
    "other_records",
]

check(
    all(
        sum(int(row[c]) for c in classes)
        == int(row["records"])
        for row in chromosomes
    ),
    "Variant classes reconcile on every chromosome",
)

for metric in expected:
    check(
        sum(int(row[metric]) for row in chromosomes)
        == summary[metric],
        f"Chromosome totals reconcile: {metric}",
    )


# ---------------------------------------------------------
# 4. Frequency and missingness spectra
# ---------------------------------------------------------

for filename, metric in [
    ("maf_spectrum.tsv", "polymorphic_snps"),
    ("mac_spectrum.tsv", "snps_with_observed_alleles"),
    ("variant_missingness_spectrum.tsv", "records"),
    ("hwe_spectrum.tsv", "hwe_defined"),
]:
    rows = read_tsv(args.results / filename)

    check(
        all(int(row["records"]) >= 0 for row in rows),
        f"Nonnegative spectrum counts: {filename}",
    )

    check(
        sum(int(row["records"]) for row in rows)
        == summary[metric],
        f"Spectrum totals reconcile: {filename}",
    )


# ---------------------------------------------------------
# 5. LD-pruned panel
# ---------------------------------------------------------

panel = read_tsv(
    args.results / "panel_chromosome_summary.tsv"
)

check(
    sorted(int(row["chromosome"]) for row in panel)
    == list(range(1, 23)),
    "Panel contains all 22 autosomes",
)

check(
    sum(int(row["panel_markers"]) for row in panel)
    == 43902,
    "43,902 LD-pruned panel markers",
)

check(
    all(
        0 < int(row["panel_markers"]) <= 2000
        for row in panel
    ),
    "Valid panel chromosome counts",
)


# ---------------------------------------------------------
# 6. Reconcile sample-centric and variant-centric analyses
# ---------------------------------------------------------

samples = read_tsv(
    args.sample_results / "master_sample_qc.tsv"
)

sample_missing = sum(
    int(row["MISSING_CT"]) for row in samples
)

sample_obs = sum(
    int(row["OBS_CT"]) for row in samples
)

check(
    sample_missing == summary["missing_genotypes"],
    "Sample/variant missing genotype counts agree",
)

check(
    sample_obs == summary["genotype_observations"],
    "Sample/variant observation counts agree",
)

check(
    math.isclose(
        sample_missing / sample_obs,
        summary["mean_missing_fraction"],
        rel_tol=1e-10,
        abs_tol=1e-12,
    ),
    "Sample/variant missingness fractions agree",
)


# ---------------------------------------------------------
# 7. Final result
# ---------------------------------------------------------

if failures:
    print(f"\n{len(failures)} VARIANT REPORTING CHECKS FAILED")
    raise SystemExit(1)

print("\nALL VARIANT REPORTING CHECKS PASSED")

#!/usr/bin/env python3
"""Streaming reconciliation of autosomal PLINK2 variant statistics."""

import argparse
import csv
import math
from collections import Counter
from itertools import zip_longest
from pathlib import Path


def stream_table(path):
    with path.open() as handle:
        for line in handle:
            if not line.startswith("##"):
                header = line.strip().split()
                header[0] = header[0].lstrip("#")
                break
        else:
            raise ValueError(f"No header: {path}")

        if len(header) != len(set(header)):
            raise ValueError(f"Duplicate columns: {path}")

        for line in handle:
            fields = line.split()

            if len(fields) != len(header):
                raise ValueError(f"Malformed record: {path}")

            yield dict(zip(header, fields))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def vector(value, expected_length):
    values = [int(x) for x in value.split(",")]

    require(
        len(values) == expected_length,
        f"Unexpected vector length: {value}"
    )

    require(
        all(x >= 0 for x in values),
        f"Negative count: {value}"
    )

    return values


def variant_key(row):
    return (
        row["CHROM"].removeprefix("chr"),
        row["ID"],
    )


def allele_key(row):
    return (
        *variant_key(row),
        row["REF"],
        row["ALT"],
    )


def reconcile_chromosome(results, chrom, expected_n):

    qc = (
        results / "02_03_chromosome_qc"
        / f"chr{chrom}.qc"
    )

    tables = [
        stream_table(
            results / "plink" / f"chr{chrom}.pvar"
        ),
        stream_table(qc / "freq.acount"),
        stream_table(qc / "missing.vmiss"),
        stream_table(qc / "genotypes.gcount"),
    ]

    counts = Counter()

    for index, records in enumerate(
        zip_longest(*tables), 1
    ):
        context = f"chr{chrom}, record {index}"

        require(
            all(r is not None for r in records),
            f"{context}: unequal table lengths"
        )

        pvar, freq, miss, geno = records

        require(
            variant_key(pvar)[0] == str(chrom),
            f"{context}: chromosome mismatch"
        )

        require(
            allele_key(pvar)
            == allele_key(freq)
            == allele_key(geno),
            f"{context}: allele or variant mismatch"
        )

        require(
            variant_key(pvar) == variant_key(miss),
            f"{context}: missingness record mismatch"
        )

        # -----------------------------------------------------
        # Reconstruct genotype and allele counts
        # -----------------------------------------------------

        n_alt = len(pvar["ALT"].split(","))

        hom_ref = int(geno["HOM_REF_CT"])

        het = vector(
            geno["HET_REF_ALT_CTS"], n_alt
        )

        two_alt = vector(
            geno["TWO_ALT_GENO_CTS"],
            n_alt * (n_alt + 1) // 2,
        )

        hap_ref = int(geno["HAP_REF_CT"])

        hap_alt = vector(
            geno["HAP_ALT_CTS"], n_alt
        )

        missing = int(geno["MISSING_CT"])

        require(
            min(hom_ref, hap_ref, missing) >= 0,
            f"{context}: negative genotype count"
        )

        require(
            hap_ref == 0 and sum(hap_alt) == 0,
            f"{context}: unexpected haploid autosomal calls"
        )

        called = hom_ref + sum(het) + sum(two_alt)

        require(
            called + missing == expected_n,
            f"{context}: genotype total mismatch"
        )

        reconstructed_alt = het.copy()

        offset = 0

        for j in range(n_alt):
            for i in range(j + 1):
                n = two_alt[offset]

                reconstructed_alt[i] += n
                reconstructed_alt[j] += n

                offset += 1

        observed_alt = vector(
            freq["ALT_CTS"], n_alt
        )

        require(
            reconstructed_alt == observed_alt,
            f"{context}: alternate allele count mismatch"
        )

        require(
            int(freq["OBS_CT"]) == 2 * called,
            f"{context}: allele observation mismatch"
        )

        reconstructed_ref = 2 * hom_ref + sum(het)

        require(
            reconstructed_ref + sum(reconstructed_alt)
            == int(freq["OBS_CT"]),
            f"{context}: total allele count mismatch"
        )

        # -----------------------------------------------------
        # Independently reconcile missingness
        # -----------------------------------------------------

        require(
            int(miss["MISSING_CT"]) == missing,
            f"{context}: missing genotype mismatch"
        )

        require(
            int(miss["OBS_CT"]) == expected_n,
            f"{context}: genotype observation mismatch"
        )

        require(
            math.isclose(
                float(miss["F_MISS"]),
                missing / expected_n,
                rel_tol=1e-5,
                abs_tol=1e-8,
            ),
            f"{context}: missingness fraction mismatch"
        )

        counts["records"] += 1
        counts["called_genotypes"] += called
        counts["missing_genotypes"] += missing
        counts["observed_alleles"] += 2 * called

        if n_alt == 1:
            counts["biallelic_records"] += 1
        else:
            counts["multiallelic_records"] += 1

    return counts


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--results", required=True, type=Path
    )

    parser.add_argument(
        "--expected-n", required=True, type=int
    )

    parser.add_argument(
        "--output", required=True, type=Path
    )

    args = parser.parse_args()

    if args.expected_n <= 0:
        parser.error("--expected-n must be positive")

    fields = [
        "records",
        "biallelic_records",
        "multiallelic_records",
        "called_genotypes",
        "missing_genotypes",
        "observed_alleles",
    ]

    totals = Counter()
    rows = []

    for chrom in range(1, 23):
        counts = reconcile_chromosome(
            args.results, chrom, args.expected_n
        )

        totals.update(counts)

        rows.append([
            chrom,
            *[counts[field] for field in fields],
        ])

        print(
            "PASS",
            f"chr{chrom}",
            counts["records"],
            "records reconciled",
            sep="\t",
            flush=True,
        )

    args.output.parent.mkdir(
        parents=True, exist_ok=True
    )

    with args.output.open("w") as handle:
        writer = csv.writer(
            handle, delimiter="\t", lineterminator="\n"
        )

        writer.writerow(["chromosome", *fields])
        writer.writerows(rows)

        writer.writerow([
            "TOTAL",
            *[totals[field] for field in fields],
        ])

    print()

    for field in fields:
        print(field, totals[field], sep="\t")

    print("\nALL VARIANT COUNTS RECONCILED")


if __name__ == "__main__":
    main()

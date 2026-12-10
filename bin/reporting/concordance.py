#!/usr/bin/env python3
"""Aggregate and validate autosomal genotype concordance."""

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


COUNT_COLUMNS = [
    "OBS_CT",
    "IBS_OBS_CT",
    "IBS0_CT",
    "IBS1_CT",
    "IBS2_CT",
    "HALFMISS_CT",
    "DIFF_CT",
]

OUTPUT_COLUMNS = [
    "IID1",
    "IID2",
    "records",
    "jointly_called",
    "concordant",
    "discordant",
    "ibs0",
    "ibs1",
    "missing_in_one",
    "missing_in_both",
    "concordance",
    "discordance_rate",
    "joint_call_rate",
    "missingness_discordance_rate",
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def ratio(numerator, denominator):
    return numerator / denominator if denominator else "NA"


def read_pairs(path):
    pairs = set()

    with path.open() as handle:
        for line in handle:
            if not line.strip():
                continue

            fields = line.split()

            require(
                len(fields) == 2,
                f"Invalid pair record: {path}",
            )

            pair = tuple(sorted(fields))

            require(
                pair[0] != pair[1],
                "Self-comparison detected",
            )

            require(
                pair not in pairs,
                "Duplicate sample pair",
            )

            pairs.add(pair)

    return pairs


def read_inventory(path):
    with path.open() as handle:
        rows = list(
            csv.DictReader(handle, delimiter="\t")
        )

    chromosomes = [
        int(row["chromosome"]) for row in rows
    ]

    require(
        sorted(chromosomes) == list(range(1, 23)),
        "Expected exactly 22 autosomes",
    )

    counts = {
        int(row["chromosome"]): int(row["records"])
        for row in rows
    }

    require(
        all(n >= 0 for n in counts.values()),
        "Invalid chromosome variant count",
    )

    return counts


def validate_counts(counts, expected_records):
    obs = counts["OBS_CT"]
    joint = counts["IBS_OBS_CT"]
    ibs0 = counts["IBS0_CT"]
    ibs1 = counts["IBS1_CT"]
    ibs2 = counts["IBS2_CT"]
    half = counts["HALFMISS_CT"]
    diff = counts["DIFF_CT"]

    require(
        all(v >= 0 for v in counts.values()),
        "Negative concordance count",
    )

    require(
        obs == expected_records,
        "Unexpected variant record count",
    )

    require(
        joint == ibs0 + ibs1 + ibs2,
        "IBS counts do not reconcile",
    )

    require(
        diff == ibs0 + ibs1 + half,
        "Discordance counts do not reconcile",
    )

    require(
        obs >= joint + half,
        "Invalid missingness counts",
    )


def read_summary(path, expected_pairs, expected_records):
    results = {}

    with path.open() as handle:
        header = handle.readline().lstrip("#").split()

        require(
            len(header) == len(set(header)),
            f"Duplicate columns: {path}",
        )

        required = {"IID1", "IID2", *COUNT_COLUMNS}

        require(
            required <= set(header),
            f"Missing required columns: {path}",
        )

        for line in handle:
            fields = line.split()

            require(
                len(fields) == len(header),
                f"Malformed record: {path}",
            )

            row = dict(zip(header, fields))

            pair = tuple(sorted([
                row["IID1"],
                row["IID2"],
            ]))

            require(
                pair in expected_pairs,
                f"Unexpected sample pair: {path}",
            )

            require(
                pair not in results,
                f"Duplicate pair: {path}",
            )

            counts = {
                c: int(row[c]) for c in COUNT_COLUMNS
            }

            try:
                validate_counts(counts, expected_records)
            except ValueError as exc:
                raise ValueError(
                    f"{path}, {pair}: {exc}"
                ) from exc

            results[pair] = counts

    require(
        set(results) == expected_pairs,
        f"Incomplete pair set: {path}",
    )

    return results


def derive_metrics(pair, counts):
    obs = counts["OBS_CT"]
    joint = counts["IBS_OBS_CT"]
    ibs0 = counts["IBS0_CT"]
    ibs1 = counts["IBS1_CT"]
    ibs2 = counts["IBS2_CT"]
    half = counts["HALFMISS_CT"]

    discordant = ibs0 + ibs1
    both_missing = obs - joint - half

    return [
        *pair,
        obs,
        joint,
        ibs2,
        discordant,
        ibs0,
        ibs1,
        half,
        both_missing,
        ratio(ibs2, joint),
        ratio(discordant, joint),
        ratio(joint, obs),
        ratio(half, obs),
    ]


def write_table(path, header, rows):
    with path.open("w") as handle:
        writer = csv.writer(
            handle,
            delimiter="\t",
            lineterminator="\n",
        )

        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("--counts", required=True, type=Path)
    parser.add_argument("--pairs", required=True, type=Path)
    parser.add_argument("--inventory", required=True, type=Path)
    parser.add_argument("--panel-markers", required=True, type=int)
    parser.add_argument("--outdir", required=True, type=Path)

    args = parser.parse_args()

    pairs = read_pairs(args.pairs)
    inventory = read_inventory(args.inventory)

    require(
        args.panel_markers > 0,
        "Invalid panel marker count",
    )

    args.outdir.mkdir(parents=True, exist_ok=True)

    totals = defaultdict(Counter)
    chromosome_rows = []

    # No repeat candidates is a valid analytical result.
    # In this case, generate header-only output tables.

    if pairs:

        for chrom in range(1, 23):

            records = read_summary(
                args.counts / f"chr{chrom}.sdiff.summary",
                pairs,
                inventory[chrom],
            )

            for pair, counts in sorted(records.items()):
                totals[pair].update(counts)

                chromosome_rows.append([
                    chrom,
                    *derive_metrics(pair, counts),
                ])

            print(
                f"PASS\tchr{chrom}\t{len(records)} pairs",
                flush=True,
            )

        panel = read_summary(
            args.counts / "panel.sdiff.summary",
            pairs,
            args.panel_markers,
        )

        print(f"PASS\tpanel\t{len(panel)} pairs")

    else:
        panel = {}
        print("No candidate pairs: writing empty reports")

    genome_rows = []
    panel_rows = []

    for pair in sorted(pairs):

        counts = totals[pair]

        validate_counts(
            counts,
            sum(inventory.values()),
        )

        genome_rows.append(
            derive_metrics(pair, counts)
        )

        panel_rows.append(
            derive_metrics(pair, panel[pair])
        )

    write_table(
        args.outdir / "chromosome_concordance.tsv",
        ["chromosome", *OUTPUT_COLUMNS],
        chromosome_rows,
    )

    write_table(
        args.outdir / "genome_concordance.tsv",
        OUTPUT_COLUMNS,
        genome_rows,
    )

    write_table(
        args.outdir / "panel_concordance.tsv",
        OUTPUT_COLUMNS,
        panel_rows,
    )

    print(f"\nCandidate pairs: {len(pairs)}")
    print(f"Chromosome comparisons: {len(chromosome_rows)}")
    print(f"Results written to: {args.outdir}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3

import argparse
import csv
import gzip
import random
from pathlib import Path

parser = argparse.ArgumentParser(
    description="Generate synthetic autosomal VCFs for WGS QC testing"
)
parser.add_argument("--outdir", required=True)
parser.add_argument("--seed", type=int, default=42)
args = parser.parse_args()

rng = random.Random(args.seed)
outdir = Path(args.outdir).resolve()
outdir.mkdir(parents=True, exist_ok=True)

N = 100
N_SNP = 2000
N_INDEL = 5
N_MULTI = 5

samples = [f"S{i:04d}" for i in range(1, N + 1)]
manifest = []


def genotype(p):
    a = int(rng.random() < p)
    b = int(rng.random() < p)
    return f"{min(a,b)}/{max(a,b)}"


for chrom in range(1, 23):

    vcf = outdir / f"chr{chrom}.vcf.gz"

    with gzip.open(vcf, "wt") as f:

        f.write("##fileformat=VCFv4.2\n")
        f.write("##source=wgs-plink-qc-synthetic-test\n")
        f.write(f"##contig=<ID=chr{chrom}>\n")
        f.write(
            '##FORMAT=<ID=GT,Number=1,Type=String,'
            'Description="Genotype">\n'
        )

        header = [
            "#CHROM", "POS", "ID", "REF", "ALT",
            "QUAL", "FILTER", "INFO", "FORMAT"
        ]

        f.write("\t".join(header + samples) + "\n")

        n_records = N_SNP + N_INDEL + N_MULTI

        for i in range(n_records):

            pos = 100000 + i * 1000
            vid = f"synthetic_{chrom}_{pos}"

            if i < N_SNP:
                ref, alt = rng.sample("ACGT", 2)

            elif i < N_SNP + N_INDEL:
                ref, alt = "A", "AT"

            else:
                ref, alt = "A", "C,G"

            p = rng.uniform(0.10, 0.45)

            gts = [genotype(p) for _ in samples]

            # Introduce genuine multiallelic genotypes.
            if "," in alt:
                gts[9] = "0/2"
                gts[10] = "1/2"
                gts[11] = "2/2"

            # Synthetic excess heterozygosity.
            if rng.random() < 0.70:
                gts[98] = "0/1"

            # Synthetic elevated missingness.
            if rng.random() < 0.15:
                gts[99] = "./."

            # One partially missing genotype per chromosome.
            if i == 0:
                gts[49] = "0/."

            # Identical genotype pairs.
            gts[96] = gts[0]
            gts[97] = gts[1]

            fields = [
                f"chr{chrom}",
                str(pos),
                vid,
                ref,
                alt,
                ".",
                "PASS",
                ".",
                "GT"
            ]

            f.write("\t".join(fields + gts) + "\n")

    manifest.append([chrom, str(vcf)])

    print(
        f"chr{chrom}: {N} samples, "
        f"{n_records} variant records"
    )


with open(outdir / "vcfs.csv", "w") as f:
    writer = csv.writer(f)
    writer.writerow(["chromosome", "vcf"])
    writer.writerows(manifest)


with open(outdir / "ground_truth.tsv", "w") as f:
    f.write("sample\tproperty\n")
    f.write("S0001\tidentical_to_S0097\n")
    f.write("S0097\tidentical_to_S0001\n")
    f.write("S0002\tidentical_to_S0098\n")
    f.write("S0098\tidentical_to_S0002\n")
    f.write("S0099\texcess_heterozygosity\n")
    f.write("S0100\thigh_missingness\n")
    f.write("S0050\tpartial_missing_genotypes\n")


print("\nSynthetic dataset complete")
print(f"Samples: {N}")
print("Chromosomes: 22")
print(f"Total records: {22 * n_records}")
print(f"Expected KING pairs: {N * (N-1) // 2}")
print(f"Manifest: {outdir / 'vcfs.csv'}")

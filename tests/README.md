# Synthetic validation dataset

This dataset contains no real human genetic data.

## Design

- 100 synthetic sample records
- 22 autosomes
- 44,000 biallelic SNPs
- 110 indel records
- 110 multiallelic records
- 44,220 total variant records
- 4,950 expected KING pairwise comparisons
- Random seed 42

## Ground truth

- S0001 and S0097: identical genotypes
- S0002 and S0098: identical genotypes
- S0099: excess heterozygosity
- S0100: elevated missingness
- S0050: partially missing genotypes

The analytical pipeline does not receive these labels.

The dataset tests technical execution and selected scientific
properties. It is not a realistic population simulation or
read-level contamination simulation.

Generated VCFs and workflow results should remain outside
the software development repository.

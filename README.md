# Capello WGS genotype characterisation — v0.2.0

Reviewable prototype, 2026-12-10. No production execution yet. Restricted research use.

## Inputs and provenance
1000 sample records (not necessarily unique people), autosomes only, GRCh38 as recorded in the project handover; confirm reference FASTA/build before release. Individual DeepVariant gVCFs were jointly genotyped with GLnexus 1.4.1 / DeepVariantWGS, as recorded in the LD technical handover dated 2026-11-22. DeepVariant version and upstream genotype DP/GQ/PASS policies have not been established. The workflow regenerates chromosome-specific PGEN triplets from the joint-genotyped VCF files using `--vcf-half-call missing`, matching the previously documented import policy. This workflow does not rerun joint genotyping or modify original files. No sex inference, VerifyBamID2, MultiQC, clinical data or automatic sample exclusions.

Required: Nextflow >=25.10 (prefer previously observed 26.04.x), Java, Python >=3.9, a pinned recent PLINK2 executable (the handover reports v2.0.0-b.1-devLM 2026-10-05; verify actual binary and supported flags). All must be available on execution nodes. SLURM profile is generic; site-specific account, queue, module/container configuration must be supplied locally. Record executable/container digest before production. Do not publish private paths or sample IDs.

Input is a CSV manifest with columns `chromosome,vcf` and exactly 22 rows, one compressed joint-genotyped VCF per autosome. Use absolute paths on the cluster; see assets/vcfs.example.csv. PGEN files are generated and published under each run’s `plink/` directory, before downstream QC. Conversion always retains the full original cohort, including in informed runs. No PASS, DP, GQ, MAF or call-rate filters at import. PGEN does not retain all VCF FORMAT annotations. Same sample IDs and order on all chromosomes; original count expected 1000 even for informed reruns. The workflow stops on inconsistencies. Use a fresh output directory for every run. Estimate storage first: full variant reports across ~45 million records may occupy many GB. Start with a synthetic test before production.

```bash
umask 077
nextflow run main.nf -profile ht_cluster -c crate.config \
  --input vcfs.csv --cohort D0 --outdir results/D0
```

For debugging without plugin, omit `-c crate.config`; this does not produce a Workflow Run RO-Crate. The plugin configuration uses nf-prov 1.7.0; verify registry access and actual plugin output on a small run. Crate may contain or copy sensitive inputs, config and paths: keep it in restricted storage and review before any sharing. Do not publish automatically. The per-task PLINK version is captured in each chromosome QC folder.

## Informed reruns
Create approved keep manifests outside this workflow, after reviewing blind output and independent QC. Explicit `#IID` header with one IID per line (if unique), or `#FID IID` (or `#FID IID SID` if required by source). No sample names provided here. Use nested manifests D1 technical quality, D2 one sample per person, D3 unrelated subset; choice and relationship cutoff must be documented. Pipeline checks keep IDs but does not enforce nesting between separate runs. Store rationale, author, date, and manifest checksum in restricted decision log. Example:

```bash
nextflow run main.nf -profile ht_cluster -c crate.config \
  --input vcfs.csv --cohort D1 \
  --keep manifests/D1.keep --outdir results/D1
```

Repeat with D2 and D3, distinct paths. Do not use prior evidence as a blind-run input.

## Stages
0. Convert VCF to PGEN, checksum VCF, record software version, validate PGEN and reconcile sample order and site/allele records.
1. Inventory PVAR and PSAM, validate cross-chromosome consistency.
2. All-record sample counts and missingness; whole-autosome summaries weighted by denominators rather than average of rates.
3. All-record allele/genotype counts, variant missingness, exploratory HWE restricted to biallelic ACGT SNPs; use all samples for frequency/HWE, not independent observations. Raw per-variant outputs retained.
4. Independent per-cohort common SNP panel (MAF >=0.05, missingness <=0.01, canonical IDs, exclude duplicate IDs, merge chromosomes, LD prune 200 kb / step 1 / r2 0.2). Filters apply only to this derived panel. Inspect logs for exact retention.
5. Heterozygosity F on pruned panel, using cohort allele frequencies.
6. All-pair KING on pruned panel; candidate thresholds 0.354, 0.177, 0.0884, cumulative counts. These are not definitive relationship labels.
7. PCA 20 PCs on pruned panel, exploratory; no ancestry assignment.
8. Restricted HTML summary and TSV sample-level counts, missingness and aggregate metrics. Original inventory is not selected-cohort inventory.

## Limitations and next iteration
This prototype does not implement full figure suite, repeat-pair full-WGS concordance, fixed D0 panel branch, PCA projection, robust outlier flagging, frequency spectrum summaries, or automatic cross-run comparison. Do not interpret rerun PC axes or F estimates as directly comparable; use fixed marker and frequency references, projection and sample-size-aware frequency comparisons in next iteration. Variant reports describe joint-called sites, not every callable genomic base. Non-reference counts and multiallelic records are representation-dependent. HWE is exploratory before relatedness and population structure are resolved. No reference ancestry panel. No filtering by DP/GQ/PASS unless verified upstream. Test flags, output schemas, resource use and nf-prov on cluster before using results. No real cohort inputs available during development.

References: https://www.cog-genomics.org/plink/2.0/basic_stats ; https://www.cog-genomics.org/plink/2.0/formats ; https://github.com/nextflow-io/nf-prov ; https://www.researchobject.org/workflow-run-crate/

Conversion reconciliation is strict: site order, chromosome, position, REF and ALT must agree; discrepancies stop the workflow. It does not check every genotype for concordance. Validate genotype concordance on a small real test before production. Nextflow cache reuse requires the same work directory and stable inputs/software. Published outputs remain restricted.

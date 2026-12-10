process CHROMOSOME_QC {
    tag "chr${chr}"
    cpus 4
    memory '12 GB'
    publishDir "${params.outdir}/02_03_chromosome_qc", mode: 'copy'
    input:
    tuple val(chr), path(pgen), path(pvar), path(psam)
    path selection
    path gate
    output:
    tuple val(chr), path("chr${chr}.common.pgen"), path("chr${chr}.common.pvar"), path("chr${chr}.common.psam"), emit: common
    path "chr${chr}.qc", emit: qc
    script:
    def keep = params.keep ? "--keep ${selection}" : ''
    """
    set -euo pipefail
    mkdir chr${chr}.qc
    Q=chr${chr}.qc
    plink2 --version > \$Q/version.txt
    plink2 --pfile chr${chr} --validate --out \$Q/validate
    plink2 --pfile chr${chr} ${keep} --autosome --missing --threads ${task.cpus} --memory 9000 --out \$Q/missing
    plink2 --pfile chr${chr} ${keep} --autosome --sample-counts --threads ${task.cpus} --memory 9000 --out \$Q/sample
    plink2 --pfile chr${chr} ${keep} --autosome --nonfounders --freq counts --threads ${task.cpus} --memory 9000 --out \$Q/freq
    plink2 --pfile chr${chr} ${keep} --autosome --geno-counts --threads ${task.cpus} --memory 9000 --out \$Q/genotypes
    plink2 --pfile chr${chr} ${keep} --autosome --max-alleles 2 --snps-only just-acgt --nonfounders --hardy --threads ${task.cpus} --memory 9000 --out \$Q/hwe
    plink2 --pfile chr${chr} ${keep} --autosome --snps-only just-acgt --max-alleles 2 --nonfounders --maf ${params.maf} --geno ${params.geno} --set-all-var-ids '@:#:\$r:\$a' --make-pgen --threads ${task.cpus} --memory 9000 --out preliminary
    plink2 --pfile preliminary --rm-dup exclude-all --make-pgen --threads ${task.cpus} --memory 9000 --out chr${chr}.common
    cp preliminary.log chr${chr}.common.log \$Q/
    """
}

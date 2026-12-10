process VCF_TO_PGEN {
    tag "chr${chr}"
    cpus 8
    memory '16 GB'
    publishDir "${params.outdir}/plink", mode: 'copy'
    input:
    tuple val(chr), path(vcf, stageAs: 'source.vcf.gz')
    output:
    tuple val(chr), path("chr${chr}.pgen"), path("chr${chr}.pvar"), path("chr${chr}.psam"), emit: triplet
    path "chr${chr}.conversion.tsv", emit: audit
    path "chr${chr}.source.sha256"
    path "chr${chr}.log"
    path "chr${chr}.validation.log"
    path "chr${chr}.version.txt"
    script:
    """
    sha256sum source.vcf.gz > chr${chr}.source.sha256
    plink2 --version > chr${chr}.version.txt
    plink2 --vcf source.vcf.gz --vcf-half-call missing --make-pgen --threads ${task.cpus} --memory 12000 --out chr${chr}
    plink2 --pfile chr${chr} --validate --out chr${chr}.validation
    reconcile_vcf.py source.vcf.gz chr${chr} ${chr} ${params.expected_n} > chr${chr}.conversion.tsv
    """
}

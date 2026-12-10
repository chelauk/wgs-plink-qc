nextflow.enable.dsl=2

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
process INVENTORY {
    cpus 1
    memory '2 GB'
    time '30m'

    publishDir "${params.outdir}/01_inventory", mode: 'copy'
    input:
    path files
    path selection
    output:
    path 'inventory.tsv', emit: report
    script:
    """
    inventory.py ${params.expected_n} ${selection} ${params.cohort} > inventory.tsv
    """
}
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
process PANEL {
    cpus 8
    memory '20 GB'
    publishDir "${params.outdir}/04_panel", mode: 'copy'
    input:
    path files
    output:
    path 'panel.pgen', emit: pgen
    path 'panel.pvar', emit: pvar
    path 'panel.psam', emit: psam
    path 'ld.prune.in', emit: markers
    path '*.log', emit: logs
    script:
    """
    set -euo pipefail
    for c in \$(seq 1 22); do echo chr\$c.common; done > merge.txt
    plink2 --pmerge-list merge.txt pfile --make-pgen --threads ${task.cpus} --memory 16000 --out common
    plink2 --pfile common --indep-pairwise ${params.ld_window} 1 ${params.ld_r2} --threads ${task.cpus} --memory 16000 --out ld
    plink2 --pfile common --extract ld.prune.in --make-pgen --threads ${task.cpus} --memory 16000 --out panel
    """
}
process STRUCTURE {
    tag "$analysis"
    cpus 8
    memory '20 GB'
    publishDir "${params.outdir}/05_07_structure", mode: 'copy'
    input:
    val analysis
    path pgen
    path pvar
    path psam
    output:
    path "${analysis}.*", emit: results
    script:
    def flags = [het:'--het --nonfounders', king:'--make-king-table counts', pca:"--pca ${params.pcs}"][analysis]
    """
    plink2 --pfile panel ${flags} --threads ${task.cpus} --memory 16000 --out ${analysis}
    """
}
process REPORT {
    cpus 2
    memory '8 GB'
    time '2h'

    publishDir "${params.outdir}/08_report", mode: 'copy'

    input:
    path qc
    path structure
    path inventory
    path markers

    output:
    path 'summary.tsv'
    path 'sample_missingness.tsv'
    path 'sample_counts.tsv'
    path 'report.html'

    script:
    """
    mkdir -p .matplotlib

    export MPLCONFIGDIR="\$PWD/.matplotlib"
    export MPLBACKEND=Agg

    report.py
    """
}
workflow {
    if (!(params.cohort in ['D0','D1','D2','D3'])) error 'Invalid cohort'
    if (params.cohort != 'D0' && params.outdir == 'results/D0') error 'Choose a distinct output directory'
    if (!params.input) error 'Supply --input with chromosome,vcf CSV'
    if (params.cohort == 'D0' && params.keep) error 'D0 must not have a keep file'
    if (params.cohort != 'D0' && !params.keep) error 'Informed run requires --keep'
    def rows = Channel.fromPath(params.input, checkIfExists:true).splitCsv(header:true).collect().map { rows ->
        def chromosomes = rows.collect { it.chromosome as Integer }
        if (chromosomes.sort() != (1..22).toList()) error 'Manifest must contain exactly one VCF per autosome'
        if (rows.any { !it.vcf || !it.vcf.endsWith('.vcf.gz') }) error 'Expected compressed VCF inputs'
        if (rows.collect { it.vcf }.unique().size() != 22) error 'Repeated VCF path'
        rows.collect { row -> tuple(row.chromosome as Integer, file(row.vcf,checkIfExists:true)) }
    }.flatMap { it }
    def selection = file(params.keep ?: "${projectDir}/assets/blind.txt",checkIfExists:true)
    VCF_TO_PGEN(rows)
    INVENTORY(VCF_TO_PGEN.out.triplet.map { c,g,v,s -> [g,v,s] }.flatten().collect(), Channel.value(selection))
    CHROMOSOME_QC(VCF_TO_PGEN.out.triplet, Channel.value(selection), INVENTORY.out.report.first())
    PANEL(CHROMOSOME_QC.out.common.map { c,g,v,s -> [g,v,s] }.flatten().collect())
    STRUCTURE(Channel.of('het','king','pca'), PANEL.out.pgen.first(), PANEL.out.pvar.first(), PANEL.out.psam.first())
    REPORT(CHROMOSOME_QC.out.qc.collect(), STRUCTURE.out.results.flatten().collect(), INVENTORY.out.report.first(), PANEL.out.markers.first())
}

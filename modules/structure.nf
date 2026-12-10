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

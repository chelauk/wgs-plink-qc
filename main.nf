nextflow.enable.dsl=2

include { VCF_TO_PGEN } from './modules/vcf_to_pgen'
include { INVENTORY } from './modules/inventory'
include { CHROMOSOME_QC } from './modules/chromosome_qc'
include { PANEL } from './modules/panel'
include { STRUCTURE } from './modules/structure'
include { REPORT } from './modules/report'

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

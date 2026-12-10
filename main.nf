nextflow.enable.dsl=2

include { VCF_TO_PGEN } from './modules/vcf_to_pgen'
include { INVENTORY } from './modules/inventory'
include { CHROMOSOME_QC } from './modules/chromosome_qc'
include { PANEL } from './modules/panel'
include { STRUCTURE } from './modules/structure'
include { REPORT } from './modules/report'
include { SAMPLE_QC } from './modules/sample_qc'
include { VARIANT_QC } from './modules/variant_qc'
include { RELATEDNESS_REPORT } from './modules/relatedness_report'
include { PCA_REPORT } from './modules/pca_report'
include { REPEAT_PAIRS } from './modules/repeat_pairs'
include { CHROM_CONCORDANCE } from './modules/chrom_concordance'
include { PANEL_CONCORDANCE } from './modules/panel_concordance'
include { CONCORDANCE_REPORT } from './modules/concordance_report'
include { INTEGRATED_QC } from './modules/integrated_qc'
include { RELATIONSHIP_NETWORKS } from './modules/relationship_networks'
include { SCIENTIFIC_REPORT } from './modules/scientific_report'

workflow {

    if (!params.analysis_revision || !(params.analysis_revision ==~ /[0-9a-f]{40}/))
        error 'Supply --analysis_revision with a full committed Git revision'

    if (!params.analysis_date || !(params.analysis_date ==~ /[0-9]{4}-[0-9]{2}-[0-9]{2}/))
        error 'Supply --analysis_date in YYYY-MM-DD format'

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
    CHROMOSOME_QC(VCF_TO_PGEN.out.triplet, Channel.value(selection), INVENTORY.out.report)
    PANEL(CHROMOSOME_QC.out.common.map { c,g,v,s -> [g,v,s] }.flatten().collect())
    STRUCTURE(Channel.of('het','king','pca'), PANEL.out.pgen, PANEL.out.pvar, PANEL.out.psam)
    REPORT(CHROMOSOME_QC.out.qc.collect(), STRUCTURE.out.results.flatten().collect(), INVENTORY.out.report, PANEL.out.markers)

    def sample_het = STRUCTURE.out.results
        .flatten()
        .filter { it.name == 'het.het' }
        .collect()

    SAMPLE_QC(
        REPORT.out.missingness,
        REPORT.out.counts,
        sample_het,
        PANEL.out.psam,
        Channel.value(file("${projectDir}/bin/reporting/sample_qc.py", checkIfExists:true)),
        Channel.value(file("${projectDir}/bin/reporting/common.py", checkIfExists:true))
    )


    VARIANT_QC(
        VCF_TO_PGEN.out.triplet.map { c,g,v,s -> v }.collect(),
        CHROMOSOME_QC.out.qc.collect(),
        INVENTORY.out.report,
        PANEL.out.pvar,
        PANEL.out.psam,
        Channel.value(file("${projectDir}/bin/reporting/variant_qc.py", checkIfExists:true)),
        Channel.value(file("${projectDir}/bin/reporting/common.py", checkIfExists:true))
    )

    def king_table = STRUCTURE.out.results
        .flatten()
        .filter { it.name == 'king.kin0' }
        .collect()

    def pca_eigenvec = STRUCTURE.out.results
        .flatten()
        .filter { it.name == 'pca.eigenvec' }
        .collect()

    def pca_eigenval = STRUCTURE.out.results
        .flatten()
        .filter { it.name == 'pca.eigenval' }
        .collect()

    RELATEDNESS_REPORT(
        king_table,
        SAMPLE_QC.out.results,
        PANEL.out.psam,
        PANEL.out.markers,
        Channel.value(file("${projectDir}/bin/reporting/relatedness.py", checkIfExists:true)),
        Channel.value(file("${projectDir}/bin/reporting/common.py", checkIfExists:true))
    )

    PCA_REPORT(
        pca_eigenvec,
        pca_eigenval,
        SAMPLE_QC.out.results,
        RELATEDNESS_REPORT.out.results,
        PANEL.out.psam,
        Channel.value(file("${projectDir}/bin/reporting/population_structure.py", checkIfExists:true)),
        Channel.value(file("${projectDir}/bin/reporting/common.py", checkIfExists:true))
    )

    REPEAT_PAIRS(RELATEDNESS_REPORT.out.results)

    def repeat_pairs_file = REPEAT_PAIRS.out.pairs
        .collect()
        .map { files ->
            if (files.size() != 1)
                error 'Expected exactly one repeat pair file'
            files[0]
        }

    CHROM_CONCORDANCE(
        VCF_TO_PGEN.out.triplet,
        repeat_pairs_file
    )

    PANEL_CONCORDANCE(
        PANEL.out.pgen,
        PANEL.out.pvar,
        PANEL.out.psam,
        repeat_pairs_file
    )

    CONCORDANCE_REPORT(
        CHROM_CONCORDANCE.out.counts.collect(),
        PANEL_CONCORDANCE.out.counts,
        repeat_pairs_file,
        INVENTORY.out.report,
        PANEL.out.markers,
        Channel.value(file("${projectDir}/bin/reporting/concordance.py", checkIfExists:true))
    )

    INTEGRATED_QC(
        SAMPLE_QC.out.results,
        RELATEDNESS_REPORT.out.results,
        PCA_REPORT.out.results,
        CONCORDANCE_REPORT.out.results,
        PANEL.out.psam,
        Channel.value(file("${projectDir}/bin/reporting/integrated_qc.py", checkIfExists:true)),
        Channel.value(file("${projectDir}/bin/reporting/common.py", checkIfExists:true))
    )

    RELATIONSHIP_NETWORKS(
        RELATEDNESS_REPORT.out.results,
        INTEGRATED_QC.out.results,
        PANEL.out.psam,
        Channel.value(file("${projectDir}/bin/reporting/relationship_networks.py", checkIfExists:true)),
        Channel.value(file("${projectDir}/bin/reporting/common.py", checkIfExists:true))
    )

    SCIENTIFIC_REPORT(
        SAMPLE_QC.out.results,
        VARIANT_QC.out.results,
        RELATEDNESS_REPORT.out.results,
        CONCORDANCE_REPORT.out.results,
        PCA_REPORT.out.results,
        INTEGRATED_QC.out.results,
        RELATIONSHIP_NETWORKS.out.results,
        PANEL.out.psam,
        Channel.value(file("${projectDir}/bin/reporting/scientific_report.py", checkIfExists:true)),
        Channel.value(params.analysis_revision),
        Channel.value(params.analysis_date),
        Channel.value(nextflow.version.toString())
    )

}

process SCIENTIFIC_REPORT {

    cpus 1
    memory '4 GB'
    time '2h'

    publishDir "${params.outdir}/10_scientific_report", mode: 'copy'

    input:
    path sample_results
    path variant_results
    path relatedness_results
    path concordance_results
    path pca_results
    path integrated_results
    path network_results
    path psam
    path report_script, stageAs: 'scripts/scientific_report.py'
    val analysis_revision
    val analysis_date
    val nextflow_version

    output:
    path 'scientific_report_internal.html', emit: internal
    path 'scientific_report_aggregate.html', emit: aggregate
    path 'report_manifest_internal.json', emit: internal_manifest
    path 'report_manifest_aggregate.json', emit: aggregate_manifest

    script:
    """
    umask 077

    SELECTED_N=\$(awk 'NF && !/^#/ {n++} END {print n+0}' "${psam}")

    PLINK_VERSION=\$(plink2 --version)

    test "\$SELECTED_N" -gt 0

    for MODE in internal aggregate
    do

        python3 scripts/scientific_report.py \
            --sample-results "${sample_results}" \
            --variant-results "${variant_results}" \
            --relatedness-results "${relatedness_results}" \
            --concordance-results "${concordance_results}" \
            --pca-results "${pca_results}" \
            --integrated-results "${integrated_results}" \
            --network-results "${network_results}" \
            --outdir . \
            --mode "\$MODE" \
            --cohort "${params.cohort}" \
            --analysis-date "${analysis_date}" \
            --genome-build "${params.genome}" \
            --expected-n "\$SELECTED_N" \
            --analysis-revision "${analysis_revision}" \
            --reporting-revision "${analysis_revision}" \
            --plink-version "\$PLINK_VERSION" \
            --nextflow-version "${nextflow_version}" \
            --singularity-version "${params.singularity_version}" \
            --nf-prov-version "${params.nf_prov_version}" \
            --container-sha256 "${params.container_sha256 ?: 'Unknown'}" \
            --container-uri "${params.container_uri ?: 'Unknown'}" \
            --maf ${params.maf} \
            --geno ${params.geno} \
            --ld-window ${params.ld_window} \
            --ld-r2 ${params.ld_r2}

    done

    test -s scientific_report_internal.html
    test -s scientific_report_aggregate.html
    test -s report_manifest_internal.json
    test -s report_manifest_aggregate.json
    """
}

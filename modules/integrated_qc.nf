process INTEGRATED_QC {

    cpus 2
    memory '4 GB'
    time '2h'

    publishDir "${params.outdir}/09_scientific", mode: 'copy'

    input:
    path sample_results
    path relatedness_results
    path pca_results
    path concordance_results
    path psam
    path integrated_script, stageAs: 'scripts/integrated_qc.py'
    path common_script, stageAs: 'scripts/common.py'

    output:
    path 'integrated_qc', emit: results

    script:
    """
    umask 077

    mkdir -p .matplotlib integrated_qc

    export MPLCONFIGDIR="\$PWD/.matplotlib"
    export MPLBACKEND=Agg

    SELECTED_N=\$(awk 'NF && !/^#/ {n++} END {print n+0}' "${psam}")

    test "\$SELECTED_N" -gt ${params.pcs}

    python3 scripts/integrated_qc.py \
        --sample-results "${sample_results}" \
        --relatedness-results "${relatedness_results}" \
        --pca-results "${pca_results}" \
        --concordance-results "${concordance_results}" \
        --expected-n "\$SELECTED_N" \
        --expected-pcs ${params.pcs} \
        --outdir integrated_qc
    """
}

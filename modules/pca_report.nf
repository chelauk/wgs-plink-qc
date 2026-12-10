process PCA_REPORT {

    cpus 2
    memory '4 GB'
    time '2h'

    publishDir "${params.outdir}/09_scientific", mode: 'copy'

    input:
    path eigenvec, stageAs: '05_07_structure/*'
    path eigenval, stageAs: '05_07_structure/*'
    path sample_results
    path relatedness_results
    path psam
    path pca_script, stageAs: 'scripts/population_structure.py'
    path common_script, stageAs: 'scripts/common.py'

    output:
    path 'pca', emit: results

    script:
    """
    umask 077

    mkdir -p .matplotlib pca

    export MPLCONFIGDIR="\$PWD/.matplotlib"
    export MPLBACKEND=Agg

    SELECTED_N=\$(awk 'NF && !/^#/ {n++} END {print n+0}' "${psam}")

    test "\$SELECTED_N" -gt ${params.pcs}

    python3 scripts/population_structure.py \
        --results . \
        --sample-results "${sample_results}" \
        --relatedness-results "${relatedness_results}" \
        --expected-n "\$SELECTED_N" \
        --expected-pcs ${params.pcs} \
        --outdir pca
    """
}

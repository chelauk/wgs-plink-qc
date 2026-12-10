process RELATEDNESS_REPORT {

    cpus 2
    memory '8 GB'
    time '2h'

    publishDir "${params.outdir}/09_scientific", mode: 'copy'

    input:
    path king, stageAs: '05_07_structure/*'
    path sample_results
    path psam
    path markers
    path relatedness_script, stageAs: 'scripts/relatedness.py'
    path common_script, stageAs: 'scripts/common.py'

    output:
    path 'relatedness', emit: results

    script:
    """
    umask 077

    mkdir -p .matplotlib relatedness

    export MPLCONFIGDIR="\$PWD/.matplotlib"
    export MPLBACKEND=Agg

    SELECTED_N=\$(awk 'NF && !/^#/ {n++} END {print n+0}' "${psam}")

    PANEL_MARKERS=\$(awk 'NF {n++} END {print n+0}' "${markers}")

    test "\$SELECTED_N" -gt 1
    test "\$PANEL_MARKERS" -gt 0

    python3 scripts/relatedness.py \
        --results . \
        --sample-results "${sample_results}" \
        --expected-n "\$SELECTED_N" \
        --panel-markers "\$PANEL_MARKERS" \
        --outdir relatedness
    """
}

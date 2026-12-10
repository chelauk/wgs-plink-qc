process CONCORDANCE_REPORT {

    cpus 1
    memory '4 GB'
    time '1h'

    publishDir "${params.outdir}/09_scientific", mode: 'copy'

    input:
    path chromosome_counts, stageAs: 'counts/*'
    path panel_counts, stageAs: 'counts/*'
    path pairs
    path inventory
    path markers
    path concordance_script, stageAs: 'scripts/concordance.py'

    output:
    path 'concordance', emit: results

    script:
    """
    umask 077

    mkdir -p concordance

    PANEL_MARKERS=\$(awk 'NF {n++} END {print n+0}' "${markers}")

    test "\$PANEL_MARKERS" -gt 0

    python3 scripts/concordance.py \
        --counts counts \
        --pairs "${pairs}" \
        --inventory "${inventory}" \
        --panel-markers "\$PANEL_MARKERS" \
        --outdir concordance
    """
}

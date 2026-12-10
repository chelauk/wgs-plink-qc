process RELATIONSHIP_NETWORKS {

    cpus 2
    memory '4 GB'
    time '2h'

    publishDir "${params.outdir}/09_scientific", mode: 'copy'

    input:
    path relatedness_results
    path integrated_results
    path psam
    path network_script, stageAs: 'scripts/relationship_networks.py'
    path common_script, stageAs: 'scripts/common.py'

    output:
    path 'relationship_networks', emit: results

    script:
    """
    umask 077

    mkdir -p .matplotlib relationship_networks

    export MPLCONFIGDIR="\$PWD/.matplotlib"
    export MPLBACKEND=Agg

    SELECTED_N=\$(awk 'NF && !/^#/ {n++} END {print n+0}' "${psam}")

    test "\$SELECTED_N" -gt 1

    python3 scripts/relationship_networks.py \
        --relatedness-results "${relatedness_results}" \
        --integrated-results "${integrated_results}" \
        --expected-n "\$SELECTED_N" \
        --outdir relationship_networks
    """
}

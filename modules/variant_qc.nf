process VARIANT_QC {

    cpus 2
    memory '8 GB'
    time '4h'

    publishDir "${params.outdir}/09_scientific", mode: 'copy'

    input:
    path pvars, stageAs: 'plink/*'
    path chromosome_qc, stageAs: '02_03_chromosome_qc/*'
    path inventory, stageAs: '01_inventory/inventory.tsv'
    path panel_pvar, stageAs: '04_panel/panel.pvar'
    path panel_psam
    path variant_script, stageAs: 'scripts/variant_qc.py'
    path common_script, stageAs: 'scripts/common.py'

    output:
    path 'variant_qc', emit: results

    script:
    """
    umask 077

    mkdir -p .matplotlib variant_qc

    export MPLCONFIGDIR="\$PWD/.matplotlib"
    export MPLBACKEND=Agg

    SELECTED_N=\$(awk 'NF && !/^#/ {n++} END {print n+0}' "${panel_psam}")

    test "\$SELECTED_N" -gt 0

    python3 scripts/variant_qc.py \
        --results . \
        --outdir variant_qc \
        --expected-n "\$SELECTED_N"
    """
}

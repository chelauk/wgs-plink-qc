process SAMPLE_QC {

    cpus 2
    memory '4 GB'
    time '1h'

    publishDir "${params.outdir}/09_scientific", mode: 'copy'

    input:
    path missingness, stageAs: '08_report/sample_missingness.tsv'
    path counts, stageAs: '08_report/sample_counts.tsv'
    path het, stageAs: '05_07_structure/*'
    path psam
    path sample_script, stageAs: 'scripts/sample_qc.py'
    path common_script, stageAs: 'scripts/common.py'

    output:
    path 'sample_qc', emit: results

    script:
    """
    umask 077

    mkdir -p .matplotlib sample_qc

    export MPLCONFIGDIR="\$PWD/.matplotlib"
    export MPLBACKEND=Agg

    SELECTED_N=\$(awk 'NF && !/^#/ {n++} END {print n+0}' "${psam}")

    test "\$SELECTED_N" -gt 0

    python3 scripts/sample_qc.py \
        --results . \
        --outdir sample_qc \
        --expected-n "\$SELECTED_N"
    """
}

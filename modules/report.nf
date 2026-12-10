process REPORT {
    cpus 2
    memory '8 GB'
    time '2h'

    publishDir "${params.outdir}/08_report", mode: 'copy'

    input:
    path qc
    path structure
    path inventory
    path markers

    output:
    path 'summary.tsv', emit: summary
    path 'sample_missingness.tsv', emit: missingness
    path 'sample_counts.tsv', emit: counts
    path 'report.html', emit: html

    script:
    """
    mkdir -p .matplotlib

    export MPLCONFIGDIR="\$PWD/.matplotlib"
    export MPLBACKEND=Agg

    report.py
    """
}

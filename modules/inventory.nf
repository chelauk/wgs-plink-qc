process INVENTORY {
    cpus 1
    memory '2 GB'
    time '30m'

    publishDir "${params.outdir}/01_inventory", mode: 'copy'
    input:
    path files
    path selection
    output:
    path 'inventory.tsv', emit: report
    script:
    """
    inventory.py ${params.expected_n} ${selection} ${params.cohort} > inventory.tsv
    """
}

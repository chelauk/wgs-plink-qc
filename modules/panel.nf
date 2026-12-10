process PANEL {
    cpus 8
    memory '20 GB'
    publishDir "${params.outdir}/04_panel", mode: 'copy'
    input:
    path files
    output:
    path 'panel.pgen', emit: pgen
    path 'panel.pvar', emit: pvar
    path 'panel.psam', emit: psam
    path 'ld.prune.in', emit: markers
    path '*.log', emit: logs
    script:
    """
    set -euo pipefail
    for c in \$(seq 1 22); do echo chr\$c.common; done > merge.txt
    plink2 --pmerge-list merge.txt pfile --make-pgen --threads ${task.cpus} --memory 16000 --out common
    plink2 --pfile common --indep-pairwise ${params.ld_window} 1 ${params.ld_r2} --threads ${task.cpus} --memory 16000 --out ld
    plink2 --pfile common --extract ld.prune.in --make-pgen --threads ${task.cpus} --memory 16000 --out panel
    """
}

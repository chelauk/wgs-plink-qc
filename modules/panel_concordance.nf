process PANEL_CONCORDANCE {

    cpus 4
    memory '8 GB'
    time '2h'

    publishDir "${params.outdir}/09_scientific/concordance_counts", mode: 'copy'

    input:
    path pgen
    path pvar
    path psam
    path pairs

    output:
    path 'panel.sdiff.summary', emit: counts
    path 'panel.log', emit: logs

    script:
    """
    umask 077

    if [ -s "${pairs}" ]; then

        plink2 \
            --pfile panel \
            --sample-diff counts-only include-missing \
            counts-cols=nobs,nobsibs,ibs0,ibs1,ibs2,halfmiss,diff \
            file="${pairs}" \
            --threads ${task.cpus} \
            --memory 6000 \
            --out panel

    else

        printf '#IID1\\tIID2\\tOBS_CT\\tIBS_OBS_CT\\tIBS0_CT\\tIBS1_CT\\tIBS2_CT\\tHALFMISS_CT\\tDIFF_CT\\n' \
            > panel.sdiff.summary

        printf 'No repeat candidates: PLINK2 concordance skipped.\\n' \
            > panel.log

    fi

    test -s panel.sdiff.summary
    """
}

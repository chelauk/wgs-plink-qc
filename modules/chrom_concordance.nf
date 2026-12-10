process CHROM_CONCORDANCE {

    tag "chr${chrom}"

    cpus 4
    memory '8 GB'
    time '4h'

    publishDir "${params.outdir}/09_scientific/concordance_counts", mode: 'copy'

    input:
    tuple val(chrom), path(pgen), path(pvar), path(psam)
    path pairs

    output:
    path "chr${chrom}.sdiff.summary", emit: counts
    path "chr${chrom}.log", emit: logs

    script:
    """
    umask 077

    if [ -s "${pairs}" ]; then

        plink2 \
            --pfile chr${chrom} \
            --sample-diff counts-only include-missing \
            counts-cols=nobs,nobsibs,ibs0,ibs1,ibs2,halfmiss,diff \
            file="${pairs}" \
            --threads ${task.cpus} \
            --memory 6000 \
            --out chr${chrom}

    else

        printf '#IID1\\tIID2\\tOBS_CT\\tIBS_OBS_CT\\tIBS0_CT\\tIBS1_CT\\tIBS2_CT\\tHALFMISS_CT\\tDIFF_CT\\n' \
            > chr${chrom}.sdiff.summary

        printf 'No repeat candidates: PLINK2 concordance skipped.\\n' \
            > chr${chrom}.log

    fi

    test -s chr${chrom}.sdiff.summary
    """
}

process SAMTOOLS_INDEX_MOTIF_PILEUP {
    tag "${meta.id}"

    input:
    tuple val(meta), path(bed, stageAs: 'pileup.bed.gz')

    output:
    tuple val(meta), path('pileup.bed.gz.tbi'), emit: index

    script:
    """
    tabix -p bed "${bed}"
    """

    stub:
    """
    touch pileup.bed.gz.tbi
    """
}

process GUNZIP_REFERENCE {
    tag "${meta.id}"

    input:
    tuple val(meta), path(reference, stageAs: 'input.gz')

    output:
    tuple val(meta), path('reference.fa'), emit: fasta

    script:
    """
    gzip -dc input.gz > reference.fa
    """

    stub:
    """
    touch reference.fa
    """
}

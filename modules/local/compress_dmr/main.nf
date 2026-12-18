process COMPRESS_DMR {
    tag "${meta.id}"
    cpus 1

    input:
    tuple val(meta), path(bed)

    output:
    tuple val(meta), path("${bed.name}.gz"), emit: dmr

    script:
    """
    gzip -c "${bed}" > "${bed.name}.gz"
    """

    stub:
    """
    gzip -c "${bed}" > "${bed.name}.gz"
    """
}

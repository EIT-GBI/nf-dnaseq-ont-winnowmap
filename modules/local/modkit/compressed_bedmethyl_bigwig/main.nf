// Modkit 0.6.4 reads plain bedMethyl or stdin for this subcommand.
process MODKIT_BEDMETHYL_BIGWIG {
    tag "${meta.id}:${mod_code}"

    input:
    tuple val(meta), path(bedmethyl), path(fai), val(mod_code)

    output:
    tuple val(meta), path("${meta.id}.${mod_code}.bw"), emit: bigwig

    script:
    def args = task.ext.args ?: ''
    """
    set -o pipefail
    gzip -cdf "${bedmethyl}" | modkit bedmethyl tobigwig - "${meta.id}.${mod_code}.bw" \\
        --sizes "${fai}" --mod-codes "${mod_code}" --nthreads ${task.cpus} ${args}
    """

    stub:
    """
    touch "${meta.id}.${mod_code}.bw"
    """
}

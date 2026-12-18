// Keep the shared Modkit command and stage the same indexed bedMethyl inputs.
// Compress its stdout within the task so the cached result is the published BED.
process MODKIT_DMR_PAIR {
    tag "${meta.id}"

    input:
    tuple val(meta),
        path(control, stageAs: 'control.bed.gz'),
        path(control_tbi, stageAs: 'control.bed.gz.tbi'),
        path(experiment, stageAs: 'experiment.bed.gz'),
        path(experiment_tbi, stageAs: 'experiment.bed.gz.tbi')
    path fasta
    val base

    output:
    tuple val(meta), path("${meta.id}.dmr.bed.gz"), path('dmr.status'), emit: dmr

    script:
    def args = task.ext.args ?: ''
    """
    set -euo pipefail
    partial="${meta.id}.dmr.bed.gz.part"
    trap 'rm -f -- "\$partial"' EXIT

    modkit dmr pair \\
        -a "${control}" \\
        -b "${experiment}" \\
        --ref "${fasta}" \\
        --base "${base}" \\
        ${args} | gzip -n -c > "\$partial"

    # Verify the entire gzip stream and distinguish an empty result.
    bytes=\$(gzip -cd "\$partial" | wc -c)
    if (( bytes == 0 )); then
        printf 'empty_result\n' > dmr.status
    else
        printf 'ok\n' > dmr.status
    fi
    mv -- "\$partial" "${meta.id}.dmr.bed.gz"
    """

    stub:
    """
    gzip -n -c < /dev/null > "${meta.id}.dmr.bed.gz"
    printf 'empty_result\n' > dmr.status
    """
}

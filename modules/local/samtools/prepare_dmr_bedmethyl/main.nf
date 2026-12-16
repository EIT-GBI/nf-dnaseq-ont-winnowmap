process SAMTOOLS_PREPARE_DMR_BEDMETHYL {
    tag "${meta.id}"

    input:
    tuple val(meta), path(pileup, stageAs: 'pileup.bed')

    output:
    tuple val(meta), path('adenine.bed.gz'), path('adenine.bed.gz.tbi'), emit: indexed

    script:
    """
    set -euo pipefail
    gzip -cdf "${pileup}" | awk '\$4 == "a" && \$10 > 0' > adenine.bed
    if [[ ! -s adenine.bed ]]; then
        echo 'The sample has no 6mA bedMethyl records with valid coverage.' >&2
        exit 1
    fi
    bgzip -c adenine.bed > adenine.bed.gz
    tabix -p bed adenine.bed.gz
    """

    stub:
    """
    touch adenine.bed.gz adenine.bed.gz.tbi
    """
}

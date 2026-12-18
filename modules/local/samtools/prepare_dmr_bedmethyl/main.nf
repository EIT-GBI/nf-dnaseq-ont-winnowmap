process SAMTOOLS_PREPARE_DMR_BEDMETHYL {
    tag "${meta.id}"

    input:
    tuple val(meta), path(pileup, stageAs: 'pileup.bed')

    output:
    tuple val(meta), path('adenine.bed.gz'), path('adenine.bed.gz.tbi'), optional: true, emit: indexed

    script:
    """
    set -euo pipefail
    gzip -cdf "${pileup}" | awk '
        \$4 == "a" && \$10 > 0 { print; found=1 }
        END { print found + 0 > "valid.count" }
    ' | bgzip -c > adenine.bed.gz
    if [[ \$(cat valid.count) == 1 ]]; then
        tabix -p bed adenine.bed.gz
    else
        rm -- adenine.bed.gz
    fi
    rm -- valid.count
    """

    stub:
    """
    touch adenine.bed.gz adenine.bed.gz.tbi
    """
}

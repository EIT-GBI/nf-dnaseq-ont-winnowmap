process SAMTOOLS_VALIDATE_MERGED_BAM {
    tag "${meta.id}"

    input:
    tuple val(meta), path(bam, stageAs: 'merged.bam'), path(bai, stageAs: 'merged.bam.bai')

    output:
    tuple val(meta), path('validated'), emit: validated

    script:
    """
    set -euo pipefail
    samtools quickcheck -v merged.bam
    samtools view -H merged.bam | awk -F '\t' '
        \$1 == "@SQ" && !seen {
            for (i = 2; i <= NF; i++) {
                if (\$i ~ /^SN:/) {
                    print substr(\$i, 4) "\t0\t1"
                    seen = 1
                    break
                }
            }
        }
        END { if (!seen) exit 1 }
    ' > index_check.bed
    samtools view -c -M -L index_check.bed merged.bam > /dev/null
    rm -- index_check.bed
    touch validated
    """

    stub:
    """
    touch validated
    """
}

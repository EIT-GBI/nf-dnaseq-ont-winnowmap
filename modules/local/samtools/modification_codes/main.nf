process SAMTOOLS_MODIFICATION_CODES {
    tag "${meta.id}"

    input:
    tuple val(meta), path(bam, stageAs: 'input.bam')

    output:
    tuple val(meta), path('modifications.txt'), emit: codes

    script:
    """
    set -euo pipefail
    samtools view -F 0x904 input.bam | awk '
        {
            mm = ""
            ml = 0
            for (i = 12; i <= NF; i++) {
                if (\$i ~ /^M[Mm]:Z:/) mm = substr(\$i, 6)
                if (\$i ~ /^M[Ll]:B:C(,|\$)/) ml = 1
            }
            if (mm == "" || !ml) next
            seen["any"] = 1
            n = split(mm, groups, ";")
            for (i = 1; i <= n; i++) {
                header = groups[i]
                sub(/,.*/, "", header)
                sub(/[.?]\$/, "", header)
                codes = substr(header, 3)
                if (header ~ /^C[+-][[:alpha:]]+\$/) {
                    if (codes ~ /m/) seen["5mC"] = 1
                    if (codes ~ /h/) seen["5hmC"] = 1
                } else if (header ~ /^A[+-][[:alpha:]]+\$/ && codes ~ /a/) {
                    seen["6mA"] = 1
                }
            }
        }
        END {
            for (code in seen) print code
        }
    ' > modifications.txt
    """

    stub:
    """
    printf 'any\n5mC\n5hmC\n6mA\n' > modifications.txt
    """
}

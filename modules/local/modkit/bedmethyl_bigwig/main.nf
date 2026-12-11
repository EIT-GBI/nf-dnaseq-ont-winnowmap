process MODKIT_BEDMETHYL_BIGWIG {
    tag "${meta.id}"

    input:
    tuple val(meta), path(bedmethyl, stageAs: 'pileup.bed'), path(fai, stageAs: 'reference.fai')

    output:
    tuple val(meta), path('*.bw'), emit: bigwig, optional: true

    script:
    def sample = meta.id.toString().replace("'", "'\"'\"'")
    """
    set -euo pipefail
    mkdir tracks

    # Keep strands and modification/motif codes separate at overlapping sites.
    gzip -cdf pileup.bed | awk '
        NF == 0 || /^#/ { next }
        NF < 18 || \$4 !~ /^[[:alnum:]_,.-]+\$/ || \$6 !~ /^[-+.]\$/ {
            print "Invalid bedMethyl record at line " NR > "/dev/stderr"
            exit 1
        }
        \$10 > 0 {
            strand = \$6 == "+" ? "plus" : (\$6 == "-" ? "minus" : "combined")
            print > ("tracks/" \$4 "." strand ".bed")
        }
    '

    shopt -s nullglob
    for track in tracks/*.bed; do
        name=\${track##*/}
        name=\${name%.bed}
        code=\${name%.*}
        code=\${code%%,*}
        modkit bedmethyl tobigwig --mod-codes "\$code" \\
            --sizes reference.fai --nthreads ${task.cpus} --suppress-progress \\
            "\$track" '${sample}'."\$name".bw
    done
    """

    stub:
    """
    touch "${meta.id}.m.plus.bw"
    """
}

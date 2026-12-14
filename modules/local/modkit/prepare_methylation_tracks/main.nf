process MODKIT_PREPARE_METHYLATION_TRACKS {
    tag "${meta.id}"

    input:
    tuple val(meta), path(codes, stageAs: 'modifications.txt'),
        path(cpg_combined, stageAs: 'cpg.combined.bed'), path(cpg_stranded, stageAs: 'cpg.stranded.bed'),
        path(adenine, stageAs: 'adenine.bed'), val(fai)
    val requested

    output:
    path 'tracks/**', type: 'file', arity: '1..*', emit: reports
    tuple val(fai), path('track_inputs/**/*.bed', arity: '0..*'), emit: track_inputs

    script:
    def sample = meta.id.toString().replace("'", "'\"'\"'")
    """
    set -euo pipefail
    sample='${sample}'
    mkdir tracks
    for pileup in cpg.combined.bed cpg.stranded.bed adenine.bed; do
        if [[ ! -e "\$pileup" ]]; then
            touch "\$pileup"
        fi
    done
    report="tracks/\$sample.methylation_status.tsv"
    printf 'modification\tstatus\tmain_sites\tplus_sites\tminus_sites\toverlapping_sites_omitted\n' > "\$report"

    keep_track() {
        local input="\$1" output="\$2"
        if [[ -s "\$input" ]]; then
            mv "\$input" "\$output"
        fi
    }

    for mark in ${requested.join(' ')}; do
        if ! grep -Fxq "\$mark" modifications.txt; then
            printf '%s\tmissing_modification_tags\t0\t0\t0\t0\n' "\$mark" >> "\$report"
            continue
        fi

        case "\$mark" in
            5mC) code=m; name=CpG_5mC ;;
            5hmC) code=h; name=CpG_5hmC ;;
            6mA) code=a; name=6mA ;;
        esac
        folder="tracks/\$name"
        prefix="\$sample.\$name"
        input_folder="track_inputs/\$name"
        mkdir -p "\$folder" "\$input_folder/strand_specific"
        : > plus.bed
        : > minus.bed
        overlaps=0

        if [[ "\$mark" == 6mA ]]; then
            gzip -cdf adenine.bed | awk '\$4 == "a" && \$6 ~ /^[-+]\$/' > selected.bed
            if [[ -s selected.bed ]]; then
                cp selected.bed "\$folder/\$prefix.genome_wide.bedmethyl.bed"
            fi
            # Pileup is sorted and emits one-base intervals. For the signed
            # viewing track, keep only sites with data on exactly one strand.
            awk '
                function flush_site() {
                    if (plus != "" && minus != "") overlaps++
                    else if (plus != "") print plus
                    else if (minus != "") print minus
                    plus = minus = ""
                }
                \$10 > 0 {
                    if (\$1 != chrom || \$2 != start) {
                        flush_site()
                        chrom = \$1
                        start = \$2
                    }
                    if (\$6 == "+") {
                        plus = \$0
                        print > "plus.bed"
                    } else {
                        minus = \$0
                        print > "minus.bed"
                    }
                }
                END {
                    flush_site()
                    print overlaps + 0 > "overlaps.txt"
                }
            ' selected.bed > main.bed
            overlaps=\$(cat overlaps.txt)
            main_name=signed_nonoverlap
        else
            gzip -cdf cpg.combined.bed | awk -v code="\$code" '\$4 == code && \$6 == "."' > selected.bed
            if [[ -s selected.bed ]]; then
                cp selected.bed "\$folder/\$prefix.combined.bedmethyl.bed"
            fi
            awk '\$10 > 0' selected.bed > main.bed
            gzip -cdf cpg.stranded.bed | awk -v code="\$code" '
                \$4 == code && \$10 > 0 && \$6 == "+" { print > "plus.bed" }
                \$4 == code && \$10 > 0 && \$6 == "-" { print > "minus.bed" }
            '
            main_name=combined
        fi

        status=ok
        if [[ ! -s main.bed ]]; then
            if (( overlaps > 0 )); then
                status=all_sites_overlap
            elif [[ -s plus.bed || -s minus.bed ]]; then
                status=strand_specific_only
            else
                status=no_valid_coverage
            fi
        fi
        printf '%s\t%s\t%d\t%d\t%d\t%d\n' "\$mark" "\$status" \\
            "\$(wc -l < main.bed)" "\$(wc -l < plus.bed)" "\$(wc -l < minus.bed)" "\$overlaps" >> "\$report"
        keep_track main.bed "\$input_folder/\$prefix.\$main_name.bed"
        keep_track plus.bed "\$input_folder/strand_specific/\$prefix.plus.bed"
        keep_track minus.bed "\$input_folder/strand_specific/\$prefix.minus.bed"
    done
    """

    stub:
    """
    mkdir -p tracks track_inputs/CpG_5mC/strand_specific
    touch "tracks/${meta.id}.methylation_status.tsv"
    touch "track_inputs/CpG_5mC/${meta.id}.CpG_5mC.combined.bed"
    touch "track_inputs/CpG_5mC/strand_specific/${meta.id}.CpG_5mC.plus.bed"
    """
}

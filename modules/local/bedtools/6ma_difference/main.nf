process BEDTOOLS_6MA_DIFFERENCE {
    tag "${meta.id}"

    input:
    tuple val(meta), path(control, stageAs: 'control.bed.gz'),
        path(experiment, stageAs: 'experiment.bed.gz'), path(fai, stageAs: 'reference.fai')

    output:
    tuple val(meta), path("${meta.id}.6mA.difference_status.tsv"),
        path("${meta.id}.6mA.difference.bw", arity: '0..*'), emit: result

    script:
    """
    set -euo pipefail
    export LC_ALL=C
    scratch=\$(mktemp -d ./difference.XXXXXXXX)
    trap 'rm -rf -- "\$scratch"' EXIT
    status=ok
    if [[ '${meta.control_status}' != ok || '${meta.experiment_status}' != ok ]]; then
        status=skipped_sample_unavailable
    else
        cut -f1,2 reference.fai > "\$scratch/sizes"
        for side in control experiment; do
            gzip -cdf "\$side.bed.gz" |
                awk '{printf "%s\t%d\t%d\t%.12g\\n", \$1, \$2, \$3, 100 * \$12 / \$10}' |
                sort -T "\$scratch" -k1,1 -k2,2n -k3,3n |
                gzip -c > "\$scratch/\$side.bg.gz"
        done
        bedtools intersect -sorted -wa -wb -a "\$scratch/control.bg.gz" -b "\$scratch/experiment.bg.gz" |
            awk 'BEGIN {OFS="\t"} \$1 == \$5 && \$2 == \$6 && \$3 == \$7 {print \$1, \$2, \$3, \$8 - \$4}' \
            > "\$scratch/difference.bg"
        if [[ -s "\$scratch/difference.bg" ]]; then
            bedGraphToBigWig "\$scratch/difference.bg" "\$scratch/sizes" "${meta.id}.6mA.difference.bw"
        else
            status=no_shared_usable_positions
        fi
    fi
    printf 'comparison\tstatus\tcontrol\tcontrol_status\texperimental\texperimental_status\tstatistical_dmr\n' > "${meta.id}.6mA.difference_status.tsv"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' '${meta.id}' "\$status"         '${meta.sample_a.replace("'", "'\"'\"'")}' '${meta.control_status}'         '${meta.sample_b.replace("'", "'\"'\"'")}' '${meta.experiment_status}'         '${meta.dmr_status}' >> "${meta.id}.6mA.difference_status.tsv"
    """

    stub:
    """
    touch "${meta.id}.6mA.difference_status.tsv"
    if [[ '${meta.control_status}' == ok && '${meta.experiment_status}' == ok ]]; then
        touch "${meta.id}.6mA.difference.bw"
    fi
    """
}

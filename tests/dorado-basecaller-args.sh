#!/usr/bin/env bash
# Run with bash tests/dorado-basecaller-args.sh from a Nextflow environment.
set -euo pipefail

project_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
test_dir="$(mktemp -d)"
trap 'rm -rf "$test_dir"' EXIT
model='/opt/models/dna_r10.4.1_e8.2_400bps_sup@v5.0.0'

mkdir "$test_dir/bin"
cat > "$test_dir/bin/dorado" <<'EOF'
#!/usr/bin/env bash
printf '<%s>\n' "$@" >&2
exit 42
EOF
chmod +x "$test_dir/bin/dorado"

export PATH="$test_dir/bin:$PATH"
export NXF_OFFLINE=true
printf '>ref\nACGT\n' > "$test_dir/reference.fa"
printf 'ref\t4\t5\t4\t5\n' > "$test_dir/reference.fa.fai"
touch "$test_dir/reads.pod5"
printf 'id,reads,reference\nSAMPLE,reads.pod5,reference.fa\n' > "$test_dir/samplesheet.csv"

check_args() (
    case_name="$1"
    param_file_codes="$2"
    shift 2
    mkdir "$test_dir/$case_name"
    cd "$test_dir/$case_name"
    cat > params.yaml <<EOF
samplesheet: '$test_dir/samplesheet.csv'
alignment:
  tool: dorado
basecalling:
  redo: true
  modified_bases: '$param_file_codes'
EOF

    # The test executable stops the pipeline after recording the real task's arguments.
    if nextflow -C "$project_dir/nextflow.config" run "$project_dir/main.nf" \
        -params-file params.yaml -ansi-log false "$@" < /dev/null > run.log 2>&1; then
        cat run.log
        exit 1
    fi
    if ! grep -Eq 'exit status \(42\)' run.log; then
        cat run.log
        exit 1
    fi
    task_stderr="$(find work -name .command.err -type f)"
    diff -u - "$task_stderr"
    printf '%s passed\n' "$case_name"
)

check_args canonical '' <<EOF
<basecaller>
<$model>
<reads.pod5>
EOF

check_args whitespace '   ' <<EOF
<basecaller>
<$model>
<reads.pod5>
EOF

check_args modified '4mC_5mC 6mA' <<EOF
<basecaller>
<$model>
<reads.pod5>
<--modified-bases>
<4mC_5mC>
<6mA>
<--models-directory>
</opt/models>
EOF

check_args cli_override '4mC_5mC 6mA' \
    --basecalling.model '/custom/models/sup' \
    --basecalling.modified_bases '5mCG_5hmCG' <<'EOF'
<basecaller>
</custom/models/sup>
<reads.pod5>
<--modified-bases>
<5mCG_5hmCG>
EOF

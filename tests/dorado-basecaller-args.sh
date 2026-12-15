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
if [[ "${DORADO_TEST_COMPLETE:-}" != 1 ]]; then
    printf '<%s>\n' "$@" >&2
    exit 42
fi

case "$1" in
    basecaller)
        printf '<%s>\n' "$@" >&2
        printf 'Test basecalls\n'
        ;;
    aligner)
        touch aligned/test.bam aligned/test.bam.bai
        ;;
    --version)
        printf '0.8.3 (test executable)\n'
        ;;
    *) exit 1 ;;
esac
EOF
cat > "$test_dir/bin/samtools" <<'EOF'
#!/usr/bin/env bash
[[ "$1" == flagstat ]] || exit 1
printf 'Test flagstat\n'
EOF
chmod +x "$test_dir/bin/dorado" "$test_dir/bin/samtools"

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

# Run with the real cluster profile and substitute local execution for Slurm and
# Apptainer. The overlay does not change any process selectors.
cat > "$test_dir/cluster-local.config" <<'EOF'
apptainer.enabled = false
process.executor = 'local'
executor.cpus = 16
executor.memory = '128 GB'
trace.fields = 'name,status,workdir'
EOF

mkdir "$test_dir/cluster"
cd "$test_dir/cluster"
export DORADO_TEST_COMPLETE=1

run_cluster() {
    local run_name="$1"
    local model_codes="$2"
    shift 2
    cat > params.yaml <<EOF
samplesheet: '$test_dir/samplesheet.csv'
alignment:
  tool: dorado
basecalling:
  redo: true
  model: '$model'
  modified_bases: '$model_codes'
bigwig:
  enabled: false
methylation:
  enabled: false
EOF
    if ! nextflow -C "$project_dir/nextflow.config,$test_dir/cluster-local.config" \
        run "$project_dir/main.nf" -profile cluster -params-file params.yaml \
        -with-trace "$run_name.tsv" -ansi-log false "$@" > "$run_name.log" 2>&1; then
        cat "$run_name.log"
        exit 1
    fi
}

basecaller_task() {
    awk -F '\t' -v field="$2" '$1 == "DORADO_BASECALLER (SAMPLE)" { print $field }' "$1.tsv"
}

run_cluster canonical ''
canonical_work="$(basecaller_task canonical 3)"
test "$(basecaller_task canonical 2)" = COMPLETED
test -f "$canonical_work/.command.sh"
if grep -q -- '--modified-bases' "$canonical_work/.command.sh"; then
    cat "$canonical_work/.command.sh"
    exit 1
fi

run_cluster canonical_resumed '' -resume
test "$(basecaller_task canonical_resumed 2)" = CACHED

run_cluster cpg '5mCG_5hmCG' -resume
cpg_work="$(basecaller_task cpg 3)"
if ! grep -Fq -- '--modified-bases 5mCG_5hmCG --models-directory /opt/models' "$cpg_work/.command.sh"; then
    cat cpg.tsv "$cpg_work/.command.sh"
    exit 1
fi
test "$(basecaller_task cpg 2)" = COMPLETED
test "$cpg_work" != "$canonical_work"
grep -Fx '<5mCG_5hmCG>' "$cpg_work/.command.err"

run_cluster cpg_resumed '5mCG_5hmCG' -resume
test "$(basecaller_task cpg_resumed 2)" = CACHED
printf 'cluster command and resume passed\n'

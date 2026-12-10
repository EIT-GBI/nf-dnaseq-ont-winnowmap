#!/usr/bin/env bash
# Run with the pipeline tools in an active Conda environment.
set -euo pipefail

project_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
data_dir="$(cd "${1:?Usage: bash tests/gzip-reference.sh /path/to/generate-test-seq-data}" && pwd)"
reads="$data_dir/data/ont/human/bam/SAMPLE1.bam"
reference="$data_dir/data/references/human/genome.fasta"
test_dir="$(mktemp -d)"
trap 'rm -rf "$test_dir"' EXIT

cd "$test_dir"
gzip -c "$reference" > genome.fasta.gzip
cat > samplesheet.csv <<EOF
id,reads,reference
SAMPLE1,$reads,genome.fasta.gzip
SAMPLE2,$reads,genome.fasta.gzip
EOF

NXF_OFFLINE=true nextflow run "$project_dir" -profile local \
    --samplesheet samplesheet.csv -output-dir results -with-trace trace.tsv -ansi-log false

test "$(grep -c 'GUNZIP_REFERENCE' trace.tsv)" -eq 1
test "$(grep -c 'SAMTOOLS_FAIDX' trace.tsv)" -eq 1
test "$(grep -c 'MERYL_COUNT' trace.tsv)" -eq 1
cmp "$reference" "$(find work -type f -name reference.fa)"
cmp "$reference.fai" "$(find work -type f -name reference.fa.fai)"
test -z "$(find results \( -name '*.fa' -o -name '*.fai' \) -print)"
for sample in SAMPLE1 SAMPLE2; do
    samtools quickcheck -v "results/aligned/$sample.sorted.bam"
    test -s "results/aligned/$sample.sorted.bam.bai"
    test -s "results/bigwig/$sample.bw"
done

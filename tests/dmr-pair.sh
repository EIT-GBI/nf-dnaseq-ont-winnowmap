#!/usr/bin/env bash
# Run with the local Winnowmap tools, bgzip, tabix, and bigWigToBedGraph on PATH.
set -euo pipefail

project_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
test_dir="$(mktemp -d)"
trap 'rm -rf "$test_dir"' EXIT
cd "$test_dir"
export NXF_OFFLINE=true

python3 - <<'PY'
import random
from pathlib import Path

rng = random.Random(17)
seq = ''.join(rng.choices('ACGT', k=1500))
seq2 = ''.join(rng.choices('ACGT', k=1500))
reference = f'>chr1\n{seq}\n>chr2\n{seq2}\n'
Path('ref.fa').write_text(reference)
Path('other.fa').write_text(reference)
for sample, modified in [('hCENP', 10), ('Igg_mouse', 2), ('unused', 6), ('untagged', None), ('different_chr', 6)]:
    reads = seq2 if sample == 'different_chr' else seq
    adenines = reads.count('A')
    with Path(f'{sample}.sam').open('w') as output:
        output.write('@HD\tVN:1.6\tSO:unknown\n')
        for read in range(12):
            fields = [f'{sample}_{read}', 4, '*', 0, 0, '*', '*', 0, 0, reads, 'I' * len(reads)]
            if modified is not None:
                fields.extend(['MM:Z:A+a?,' + ','.join(['0'] * adenines) + ';',
                               'ML:B:C,' + ','.join(['255' if read < modified else '0'] * adenines)])
            output.write('\t'.join(map(str, fields)) + '\n')
PY

for sample in hCENP Igg_mouse unused untagged different_chr; do
    samtools view -bo "$sample.bam" "$sample.sam"
done
samtools faidx ref.fa
cat > samples.csv <<'CSV'
id,reads,reference
hCENP,hCENP.bam,ref.fa
Igg_mouse,Igg_mouse.bam,ref.fa
unused,unused.bam,ref.fa
untagged,untagged.bam,ref.fa
CSV

cat > comparisons.csv <<'CSV'
comparison,sample_a,sample_b
hCENP_vs_Igg_mouse,hCENP,Igg_mouse
CSV
cat > dmr.yaml <<'YAML'
dmr:
  enabled: true
  comparisons: comparisons.csv
YAML
printf 'chr1\t0\t500\tregion_one\n' > "region set.bed"
cp dmr.yaml regions.yaml
printf '  regions_bed: "region set.bed"\n' >> regions.yaml

run() {
    local name="$1"
    shift
    nextflow run "$project_dir" --samplesheet samples.csv \
        -output-dir "$name" -with-trace "$name.tsv" -ansi-log false "$@" > "$name.log" 2>&1
}

run baseline || { cat baseline.log; exit 1; }
test ! -e baseline/methylation/dmr
if rg -q 'MODKIT_PILEUP \(|MODKIT_PILEUP_CPG_STRANDED' baseline.tsv; then exit 1; fi
gzip -t baseline/methylation/6mA/hCENP.6mA.genome_wide.bedmethyl.bed.gz

run dmr -params-file dmr.yaml -resume || { cat dmr.log; exit 1; }
test "$(find dmr/methylation/dmr -name '*.dmr.bed.gz' | wc -l)" -eq 1
gzip -t dmr/methylation/dmr/hCENP_vs_Igg_mouse/hCENP_vs_Igg_mouse.dmr.bed.gz
bigWigToBedGraph dmr/methylation/dmr/hCENP_vs_Igg_mouse/hCENP_vs_Igg_mouse.6mA.difference.bw stdout |
    awk '$4 > -66.66 || $4 < -66.67 { exit 1 } END { if (NR == 0) exit 1 }'
test "$(rg -c 'SAMTOOLS_PREPARE_DMR_BEDMETHYL' dmr.tsv)" -eq 2
awk -F '\t' '/WINNOWMAP_WINNOWMAP|MODKIT_PILEUP_6MA/ { if ($5 != "CACHED") exit 1; seen++ } END { if (seen != 7) exit 1 }' dmr.tsv
dmr_task=$(find work -name hCENP_vs_Igg_mouse.dmr.bed.gz -type f)
test -s "$dmr_task"
gzip -t "$dmr_task"
test -z "$(find work -type f \( -name '*.dmr.bed' -o -name '*.dmr.bed.gz.part' \))"
rg -q -- '--base "A"' "${dmr_task%/*}/.command.sh"
rg -q -- '--single-code a' "${dmr_task%/*}/.command.sh"
if rg -q -- '--cpg|--regions-bed' "${dmr_task%/*}/.command.sh"; then exit 1; fi

run dmr_resumed -params-file dmr.yaml -resume || { cat dmr_resumed.log; exit 1; }
awk -F '\t' '$4 == "MODKIT_DMR_PAIR (hCENP_vs_Igg_mouse)" {
    if ($5 != "CACHED") exit 1
    seen++
} END { if (seen != 1) exit 1 }' dmr_resumed.tsv
cmp "$dmr_task" dmr_resumed/methylation/dmr/hCENP_vs_Igg_mouse/hCENP_vs_Igg_mouse.dmr.bed.gz
test "$(find work -name hCENP_vs_Igg_mouse.dmr.bed.gz -type f | wc -l)" -eq 1

run regions -params-file regions.yaml -resume || { cat regions.log; exit 1; }
region_result=regions/methylation/dmr/hCENP_vs_Igg_mouse/hCENP_vs_Igg_mouse.dmr.bed.gz
gzip -cd "$region_result" | awk -F '\t' 'NR != 1 || $1 != "chr1" || $2 != 0 || $3 != 500 || $4 != "region_one" { exit 1 } END { if (NR != 1) exit 1 }'
awk -F '\t' '/SAMTOOLS_PREPARE_DMR_BEDMETHYL/ { if ($5 != "CACHED") exit 1; seen++ } END { if (seen != 2) exit 1 }' regions.tsv

# The DMR process receives the regions path in task arguments. Its contents
# must also invalidate the DMR task if the file changes at the same path.
printf 'chr1\t500\t1000\tregion_two\n' > "region set.bed"
run changed_regions -params-file regions.yaml -resume || { cat changed_regions.log; exit 1; }
gzip -cd changed_regions/methylation/dmr/hCENP_vs_Igg_mouse/hCENP_vs_Igg_mouse.dmr.bed.gz |
    rg $'^chr1\t500\t1000\tregion_two\t'

cat >> comparisons.csv <<'CSV'
hCENP_vs_unused,hCENP,unused
CSV
cp dmr.yaml dmr_only.yaml
printf 'methylation:\n  enabled: false\n' >> dmr_only.yaml
run dmr_only -params-file dmr_only.yaml -resume || { cat dmr_only.log; exit 1; }
test "$(find dmr_only/methylation/dmr -name '*.dmr.bed.gz' | wc -l)" -eq 2
test -s dmr_only/methylation/dmr/hCENP_vs_unused/hCENP_vs_unused.dmr.bed.gz
test ! -e dmr_only/methylation/6mA/hCENP.6mA.unstranded.bw
test "$(rg -c 'SAMTOOLS_PREPARE_DMR_BEDMETHYL' dmr_only.tsv)" -eq 3

expect_failure() {
    local name="$1" expected="$2"
    shift 2
    if run "$name" -params-file dmr.yaml -resume "$@"; then
        cat "$name.log"
        exit 1
    fi
    rg -Fq "$expected" "$name.log" || { cat "$name.log"; exit 1; }
}

printf 'comparison,sample_a,sample_b\nwrong,hCENP,unknown\n' > comparisons.csv
expect_failure unknown 'unknown sample ID'
printf 'comparison,sample_a,sample_b\nwrong,hCENP,untagged\n' > comparisons.csv
run no_6ma -params-file dmr.yaml -resume || { cat no_6ma.log; exit 1; }
rg -F $'wrong\tskipped_sample_unavailable\thCENP\tok\tuntagged\tmissing_modification_tags\tskipped_no_usable_6mA' no_6ma/methylation/dmr/wrong/wrong.6mA.difference_status.tsv
test ! -e no_6ma/methylation/dmr/wrong/wrong.6mA.difference.bw
test ! -e no_6ma/methylation/dmr/wrong/wrong.dmr.bed.gz
sed 's/Igg_mouse.bam,ref.fa/Igg_mouse.bam,other.fa/' samples.csv > different.csv
printf 'comparison,sample_a,sample_b\nwrong,hCENP,Igg_mouse\n' > comparisons.csv
expect_failure different_reference 'requires the same reference FASTA' --samplesheet different.csv

cp samples.csv disjoint.csv
printf 'different_chr,different_chr.bam,ref.fa\n' >> disjoint.csv
printf 'comparison,sample_a,sample_b\nseparate,hCENP,different_chr\n' > comparisons.csv
run separate -params-file dmr_only.yaml --samplesheet disjoint.csv -resume || { cat separate.log; exit 1; }
rg -F $'separate\tno_shared_usable_positions\thCENP\tok\tdifferent_chr\tok\tskipped_insufficient_data' separate/methylation/dmr/separate/separate.6mA.difference_status.tsv
test ! -e separate/methylation/dmr/separate/separate.6mA.difference.bw
test ! -e separate/methylation/dmr/separate/separate.dmr.bed.gz
test -z "$(find work -type f \( -name '*.dmr.bed' -o -name '*.dmr.bed.gz.part' \))"

printf 'DMR pair tests passed\n'

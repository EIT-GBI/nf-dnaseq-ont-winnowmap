#!/usr/bin/env bash
# Run with the local Winnowmap tools on PATH.
set -euo pipefail

project_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
test_dir="$(mktemp -d)"
trap 'rm -rf "$test_dir"' EXIT
cd "$test_dir"
export NXF_OFFLINE=true

python3 - <<'PY'
import random
from pathlib import Path
rng = random.Random(21)
seq = ''.join(rng.choices('ACGT', k=1600))
Path('ref.fa').write_text(f'>chr1\n{seq}\n')
for name in ('part_a', 'part_b', 'single'):
    values = [name, 4, '*', 0, 0, '*', '*', 0, 0, seq, 'I' * len(seq)]
    Path(f'{name}.sam').write_text('@HD\tVN:1.6\n' + '\t'.join(map(str, values)) + '\n')
PY
for input in part_a part_b single; do
    samtools view -bo "$input.bam" "$input.sam"
done
samtools faidx ref.fa
cat > samples.csv <<'CSV'
id,reads,reference
merged,part_a.bam,ref.fa
merged,part_b.bam,ref.fa
single,single.bam,ref.fa
CSV

run() {
    local name="$1"
    shift
    if ! nextflow run "$project_dir" --samplesheet "$test_dir/samples.csv" -params-file settings.yaml \
        -with-trace "$name.tsv" -ansi-log false \
        "$@" > "$name.log" 2>&1; then
        cat "$name.log"
        exit 1
    fi
}

for filtering in true false; do
    mkdir "$filtering"
    cd "$filtering"
    cat > settings.yaml <<YAML
alignment:
  tool: minimap2
filter:
  enabled: $filtering
methylation:
  enabled: false
bigwig:
  enabled: false
YAML
    run baseline
    final=aligned
    single=single.sorted
    if [[ $filtering == true ]]; then final=filtered; single=single.filtered; fi
    test "$(find "results/$final" -name '*.bam' | wc -l)" -eq 2
    test -s "results/$final/merged.bam.bai"
    test -s "results/$final/$single.bam.bai"
    test "$(samtools view -c "results/$final/merged.bam")" -eq 2

    parts=$(find "$PWD/work" -type f -name 'merged_[12].*.bam')
    test -n "$parts"
    # Simulate links left by an earlier pipeline version that published parts.
    while IFS= read -r part; do
        folder=aligned
        if [[ $part == *.filtered.bam ]]; then folder=filtered; fi
        mkdir -p "results/$folder"
        ln -s "$part" "results/$folder/${part##*/}"
        ln -s "$part.bai" "results/$folder/${part##*/}.bai"
    done <<< "$parts"

    if [[ $filtering == true ]]; then
        # Refuse cleanup when a cached merged BAM has an unreadable index.
        merged_index=$(find work -type f -name merged.bam.bai)
        cp "$merged_index" saved.bai
        printf 'broken index\n' > "$merged_index"
        if nextflow run "$project_dir" --samplesheet "$test_dir/samples.csv" -params-file settings.yaml \
            --keep_intermediate_bams false -resume -ansi-log false > broken.log 2>&1; then
            cat broken.log
            exit 1
        fi
        rg -q 'SAMTOOLS_VALIDATE_MERGED_BAM \(merged\)' broken.log
        while IFS= read -r part; do test -s "$part" && test -s "$part.bai"; done <<< "$parts"
        mv saved.bai "$merged_index"
    fi

    run cleanup --keep_intermediate_bams false -resume
    rg 'SAMTOOLS_VALIDATE_MERGED_BAM \(merged\)' cleanup.tsv
    test -z "$(find results -name 'merged_[12].*.bam*')"
    test -z "$(find work -type f -name 'merged_[12].*.bam*')"
    test "$(samtools view -c "results/$final/merged.bam")" -eq 2
    test "$(samtools view -c "results/$final/$single.bam")" -eq 1
    samtools quickcheck -u "$test_dir"/{part_a,part_b,single}.bam

    run resumed -resume
    awk -F '\t' '/MINIMAP2_ALIGN \(merged_[12]\)/ { if ($5 != "COMPLETED") exit 1; n++ } END { if (n != 2) exit 1 }' resumed.tsv
    awk -F '\t' '/MINIMAP2_ALIGN \(single\)/ { if ($5 != "CACHED") exit 1; n++ } END { if (n != 1) exit 1 }' resumed.tsv
    test "$(samtools view -c "results/$final/merged.bam")" -eq 2
    cd ..
done

printf 'BAM storage tests passed\n'

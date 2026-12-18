#!/usr/bin/env bash
# Run with Nextflow, samtools, modkit 0.6.4 and bigWigToBedGraph on PATH.
set -euo pipefail

project_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
test_dir="$(mktemp -d)"
trap 'rm -rf "$test_dir"' EXIT
cd "$test_dir"
export PATH="$project_dir/bin:$PATH"

printf '>chr1\nAAACGTAGCAAA\n' > reference.fa
samtools faidx reference.fa
printf '>chr1\nAAAAAAAAAAAA\n' > no-cpg.fa
samtools faidx no-cpg.fa
cat > reads.sam <<'SAM'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:12
forward1	0	chr1	1	60	12M	*	0	0	AAACGTAGCAAA	IIIIIIIIIIII	MM:Z:C+mh?,0;A+a?,0;	ML:B:C,255,0,255
forward2	0	chr1	1	60	12M	*	0	0	AAACGTAGCAAA	IIIIIIIIIIII	MM:Z:C+mh?,0;A+a?,0;	ML:B:C,255,0,255
forward3	0	chr1	1	60	12M	*	0	0	AAACGTAGCAAA	IIIIIIIIIIII	MM:Z:C+mh?,0;A+a?,0;	ML:B:C,0,255,255
reverse	16	chr1	1	60	12M	*	0	0	AAACGTAGCAAA	IIIIIIIIIIII	MM:Z:C+mh?,1;	ML:B:C,255,0
SAM
samtools view -bo reads.bam reads.sam
samtools index reads.bam
cut -f 1-11 reads.sam | samtools view -bo untagged.bam -
samtools index untagged.bam
sed -E 's/C\+mh\?,1;/C+m?,1;/; s/C\+mh\?,0;/C+m?,0;/; s/ML:B:C,255,0,255/ML:B:C,255,255/; s/ML:B:C,0,255,255/ML:B:C,0,255/; s/ML:B:C,255,0$/ML:B:C,255/' reads.sam \
    | samtools view -bo no_h.bam -
samtools index no_h.bam

printf '6mA\n' > adenine_codes.txt
touch empty.bed
cat > overlaps.bed <<'BED'
chr1	1	2	a	4	+	1	2	255,0,0	4	50.00	2	2	0	0	0	0	0
chr1	4	5	a	4	+	4	5	255,0,0	4	25.00	1	3	0	0	0	0	0
chr1	4	5	a	8	-	4	5	255,0,0	8	75.00	6	2	0	0	0	0	0
chr1	8	9	a	4	-	8	9	255,0,0	4	75.00	3	1	0	0	0	0	0
BED
awk '$2 == 4' overlaps.bed > all_overlap.bed
gzip -c overlaps.bed > overlaps.bed.gz

cat > control.bed <<'BED'
chr1	1	2	a	4	+	1	2	255,0,0	4	50.00	2	2	0	0	0	0	0
chr1	2	3	a	4	-	2	3	255,0,0	4	50.00	2	2	0	0	0	0	0
chr1	8	9	a	4	-	8	9	255,0,0	4	75.00	3	1	0	0	0	0	0
BED
cat > experiment.bed <<'BED'
chr1	1	2	a	4	-	1	2	255,0,0	4	75.00	3	1	0	0	0	0	0
chr1	2	3	a	4	+	2	3	255,0,0	4	25.00	1	3	0	0	0	0	0
chr1	7	8	a	4	+	7	8	255,0,0	4	100.00	4	0	0	0	0	0	0
chr1	8	9	a	0	-	8	9	255,0,0	0	0.00	0	0	0	0	0	0	0
BED
awk '$2 == 7' experiment.bed > disjoint.bed
gzip -c control.bed > control.bed.gz

cat > main.nf <<EOF_NF
include { SAMTOOLS_MODIFICATION_CODES } from '$project_dir/modules/local/samtools/modification_codes/main.nf'
include { MODKIT_PILEUP as MODKIT_PILEUP_CPG_COMBINED } from '$project_dir/modules/modkit/pileup/main.nf'
include { MODKIT_PILEUP as MODKIT_PILEUP_CPG_STRANDED } from '$project_dir/modules/modkit/pileup/main.nf'
include { MODKIT_PILEUP as MODKIT_PILEUP_6MA } from '$project_dir/modules/modkit/pileup/main.nf'
include { MODKIT_PREPARE_METHYLATION_TRACKS } from '$project_dir/modules/local/modkit/prepare_methylation_tracks/main.nf'
include { MODKIT_BEDMETHYL_BIGWIG } from '$project_dir/modules/local/modkit/compressed_bedmethyl_bigwig/main.nf'
include { BEDTOOLS_6MA_DIFFERENCE } from '$project_dir/modules/local/bedtools/6ma_difference/main.nf'
include { differenceInputs } from '$project_dir/main.nf'
include { modkitPileupInputs; cpgPileupSamples; methylationConversionInputs } from '$project_dir/main.nf'
include { methylationBigwigInputs; methylationTrackResults } from '$project_dir/main.nf'

workflow {
    main:
    requested = ['5mC', '5hmC', '6mA']
    reference = file('reference.fa')
    reference_index = file('reference.fa.fai')
    bam_inputs = channel.of(
        tuple([id: 'dyad'], file('reads.bam'), file('reads.bam.bai'), reference, reference_index),
        tuple([id: 'untagged'], file('untagged.bam'), file('untagged.bam.bai'), reference, reference_index),
        tuple([id: 'no_h'], file('no_h.bam'), file('no_h.bam.bai'), reference, reference_index),
        tuple([id: 'no_cpg'], file('reads.bam'), file('reads.bam.bai'), file('no-cpg.fa'), file('no-cpg.fa.fai'))
    )
    SAMTOOLS_MODIFICATION_CODES(bam_inputs.map { meta, bam, bai, fasta, fai -> tuple(meta, bam) })
    inputs = bam_inputs.map { meta, bam, bai, fasta, fai -> tuple(meta.id, meta, bam, bai, fasta, fai) }
        .join(SAMTOOLS_MODIFICATION_CODES.out.codes.map { meta, codes -> tuple(meta.id, codes) })
        .map { id, meta, bam, bai, fasta, fai, codes -> tuple(meta, bam, bai, fasta, fai, codes) }

    cpg = modkitPileupInputs(cpgPileupSamples(inputs, requested))
    MODKIT_PILEUP_CPG_COMBINED(cpg.bam, cpg.fasta)
    if (params.methylation.strand_specific) {
        MODKIT_PILEUP_CPG_STRANDED(cpg.bam, cpg.fasta)
    }
    adenine = modkitPileupInputs(inputs.filter { meta, bam, bai, fasta, fai, codes ->
        codes.text.readLines().contains('6mA')
    })
    MODKIT_PILEUP_6MA(adenine.bam, adenine.fasta)

    empty = file('empty.bed')
    adenine_codes = file('adenine_codes.txt')
    overlap_cases = channel.of(
        tuple([id: 'overlap', fai: reference_index], adenine_codes, empty, empty, file('overlaps.bed.gz'), reference_index),
        tuple([id: 'all_overlap'], adenine_codes, empty, empty, file('all_overlap.bed'), reference_index),
        tuple([id: 'no_coverage'], adenine_codes, empty, empty, empty, reference_index),
        tuple([id: 'control', fai: reference_index], adenine_codes, empty, empty, file('control.bed.gz'), reference_index),
        tuple([id: 'experiment', fai: reference_index], adenine_codes, empty, empty, file('experiment.bed'), reference_index),
        tuple([id: 'disjoint', fai: reference_index], adenine_codes, empty, empty, file('disjoint.bed'), reference_index)
    )
    methylation = methylationConversionInputs(
        inputs,
        MODKIT_PILEUP_CPG_COMBINED.out.bedmethyl,
        params.methylation.strand_specific ? MODKIT_PILEUP_CPG_STRANDED.out.bedmethyl : channel.empty(),
        MODKIT_PILEUP_6MA.out.bedmethyl
    ).mix(overlap_cases)
    MODKIT_PREPARE_METHYLATION_TRACKS(methylation, requested, [], params.methylation.strand_specific, params.methylation.signed_nonoverlap)
    pairs = channel.value([pairs: [
        [id: 'difference', sample_a: 'control', sample_b: 'experiment'],
        [id: 'disjoint', sample_a: 'control', sample_b: 'disjoint'],
        [id: 'duplicate', sample_a: 'control', sample_b: 'overlap'],
    ]])
    BEDTOOLS_6MA_DIFFERENCE(differenceInputs(pairs, MODKIT_PREPARE_METHYLATION_TRACKS.out.sixma,
        channel.empty(), channel.empty()))
    MODKIT_BEDMETHYL_BIGWIG(methylationBigwigInputs(MODKIT_PREPARE_METHYLATION_TRACKS.out.track_inputs))

    publish:
    differences = BEDTOOLS_6MA_DIFFERENCE.out.result
    methylation_tracks = methylationTrackResults(
        MODKIT_BEDMETHYL_BIGWIG.out.bigwig,
        MODKIT_PREPARE_METHYLATION_TRACKS.out.reports
    )
}

output {
    differences { path { record -> record.drop(1).flatten() >> 'differences/' } }
    methylation_tracks { path { record -> record[0] >> record[1] } }
}
EOF_NF

NXF_OFFLINE=true nextflow -C "$project_dir/nextflow.config" run . -ansi-log false

result_file() {
    if [[ -f "results/methylation/$1" ]]; then
        printf '%s\n' "results/methylation/$1"
    fi
}
check_track() {
    bigWigToBedGraph "$(result_file "$1.bw")" stdout | diff -u <(printf '%b\n' "$2") -
}
check_status() {
    grep -Fx "$(printf '%b' "$2")" "$(result_file "$1.methylation_status.tsv")"
}

# Valid counts for both strands are pooled at a CpG dyad.
check_track CpG_5mC/dyad.CpG_5mC.combined 'chr1\t3\t4\t75'
check_track CpG_5hmC/dyad.CpG_5hmC.combined 'chr1\t3\t4\t25'
gzip -t "$(result_file CpG_5mC/dyad.CpG_5mC.combined.bedmethyl.bed.gz)"
gzip -t "$(result_file CpG_5hmC/dyad.CpG_5hmC.combined.bedmethyl.bed.gz)"
# bigWigToBedGraph coalesces adjacent equal values for display. Inspect the
# stored single-section fixture to verify that the original intervals survive.
python3 - "$(result_file 6mA/control.6mA.unstranded.bw)" <<'PY_BW'
from pathlib import Path
import struct
import sys
import zlib

data = Path(sys.argv[1]).read_bytes()
start, end = struct.unpack_from('<QQ', data, 16)
section = zlib.decompress(data[start + 8:end])
assert struct.unpack_from('<BBH', section, 20) == (1, 0, 3)
assert list(struct.iter_unpack('<IIf', section[24:])) == [(1, 2, 50), (2, 3, 50), (8, 9, 75)]
PY_BW
check_status no_h '5hmC\tcombined\tmissing_modification_tags\t0'
check_status untagged '6mA\tunstranded\tmissing_modification_tags\t0'
check_status no_cpg '5mC\tcombined\tno_valid_coverage\t0'
check_status no_coverage '6mA\tunstranded\tno_valid_coverage\t0'
check_status overlap '6mA\tunstranded\tduplicate_coordinates\t1'
gzip -cd "$(result_file overlap.6mA.duplicate_coordinates.tsv.gz)" | grep -Fx $'chr1\t4\t5\t2'
test ! -e results/methylation/6mA/overlap.6mA.unstranded.bw
test -z "$(find results -name '*.signed_nonoverlap.bw' -o -name '*.plus.bw' -o -name '*.minus.bw')"
bigWigToBedGraph results/differences/difference.6mA.difference.bw stdout |
    diff -u <(printf 'chr1\t1\t2\t25\nchr1\t2\t3\t-25\n') -
grep -F $'disjoint\tno_shared_usable_positions' results/differences/disjoint.6mA.difference_status.tsv
grep -F $'duplicate\tskipped_sample_unavailable\tcontrol\tok\toverlap\tduplicate_coordinates' \
    results/differences/duplicate.6mA.difference_status.tsv
test ! -e results/differences/disjoint.6mA.difference.bw
test ! -e results/differences/duplicate.6mA.difference.bw

NXF_OFFLINE=true nextflow -C "$project_dir/nextflow.config" run . -ansi-log false -resume \
    --methylation.strand_specific true --methylation.signed_nonoverlap true -output-dir optional
mv results default-results
mv optional results
check_track CpG_5mC/strand_specific/dyad.CpG_5mC.plus 'chr1\t3\t4\t66.6667'
check_track CpG_5mC/strand_specific/dyad.CpG_5mC.minus 'chr1\t4\t5\t100'
check_track 6mA/overlap.6mA.signed_nonoverlap 'chr1\t1\t2\t50\nchr1\t8\t9\t-75'
check_track 6mA/strand_specific/overlap.6mA.plus 'chr1\t1\t2\t50\nchr1\t4\t5\t25'
check_track 6mA/strand_specific/overlap.6mA.minus 'chr1\t4\t5\t75\nchr1\t8\t9\t75'
check_status all_overlap '6mA\tsigned_nonoverlap\tall_sites_overlap\t0'

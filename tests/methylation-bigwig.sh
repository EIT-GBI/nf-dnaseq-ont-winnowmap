#!/usr/bin/env bash
# Run with Nextflow, samtools, modkit 0.6.4 and bigWigToBedGraph on PATH.
set -euo pipefail

project_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
test_dir="$(mktemp -d)"
trap 'rm -rf "$test_dir"' EXIT
cd "$test_dir"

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

cat > main.nf <<EOF_NF
include { SAMTOOLS_MODIFICATION_CODES } from '$project_dir/modules/local/samtools/modification_codes/main.nf'
include { MODKIT_PILEUP as MODKIT_PILEUP_CPG_COMBINED } from '$project_dir/modules/modkit/pileup/main.nf'
include { MODKIT_PILEUP as MODKIT_PILEUP_CPG_STRANDED } from '$project_dir/modules/modkit/pileup/main.nf'
include { MODKIT_PILEUP as MODKIT_PILEUP_6MA } from '$project_dir/modules/modkit/pileup/main.nf'
include { MODKIT_PREPARE_METHYLATION_TRACKS } from '$project_dir/modules/local/modkit/prepare_methylation_tracks/main.nf'
include { MODKIT_BEDMETHYL_BIGWIG } from '$project_dir/modules/modkit/bedmethyl_bigwig/main.nf'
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
    MODKIT_PILEUP_CPG_STRANDED(cpg.bam, cpg.fasta)
    adenine = modkitPileupInputs(inputs.filter { meta, bam, bai, fasta, fai, codes ->
        codes.text.readLines().contains('6mA')
    })
    MODKIT_PILEUP_6MA(adenine.bam, adenine.fasta)

    empty = file('empty.bed')
    adenine_codes = file('adenine_codes.txt')
    overlap_cases = channel.of(
        tuple([id: 'overlap'], adenine_codes, empty, empty, file('overlaps.bed.gz'), reference_index),
        tuple([id: 'all_overlap'], adenine_codes, empty, empty, file('all_overlap.bed'), reference_index),
        tuple([id: 'no_coverage'], adenine_codes, empty, empty, empty, reference_index)
    )
    methylation = methylationConversionInputs(
        inputs,
        MODKIT_PILEUP_CPG_COMBINED.out.bedmethyl,
        MODKIT_PILEUP_CPG_STRANDED.out.bedmethyl,
        MODKIT_PILEUP_6MA.out.bedmethyl
    ).mix(overlap_cases)
    MODKIT_PREPARE_METHYLATION_TRACKS(methylation, requested)
    MODKIT_BEDMETHYL_BIGWIG(methylationBigwigInputs(MODKIT_PREPARE_METHYLATION_TRACKS.out.track_inputs))

    publish:
    methylation_tracks = methylationTrackResults(
        MODKIT_BEDMETHYL_BIGWIG.out.bigwig,
        MODKIT_PREPARE_METHYLATION_TRACKS.out.reports
    )
}

output {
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

# Three plus reads and one minus read contribute to the dyad. Its weighted
# 5mC value is 75, rather than the unweighted mean of the strand percentages.
check_track CpG_5mC/dyad.CpG_5mC.combined 'chr1\t3\t4\t75'
check_track CpG_5hmC/dyad.CpG_5hmC.combined 'chr1\t3\t4\t25'
check_track CpG_5mC/strand_specific/dyad.CpG_5mC.plus 'chr1\t3\t4\t66.6667'
check_track CpG_5mC/strand_specific/dyad.CpG_5mC.minus 'chr1\t4\t5\t100'
check_track 6mA/dyad.6mA.signed_nonoverlap 'chr1\t0\t1\t100'
test -s "$(result_file CpG_5mC/dyad.CpG_5mC.combined.bedmethyl.bed)"
test -s "$(result_file CpG_5hmC/dyad.CpG_5hmC.combined.bedmethyl.bed)"
test -s "$(result_file 6mA/dyad.6mA.genome_wide.bedmethyl.bed)"

check_status no_h '5hmC\tmissing_modification_tags\t0\t0\t0\t0'
check_status untagged '5mC\tmissing_modification_tags\t0\t0\t0\t0'
check_status no_cpg '5mC\tno_valid_coverage\t0\t0\t0\t0'
test -z "$(find results -name 'no_h.CpG_5hmC*.bw' -o -name 'untagged.*.bw')"
check_track 6mA/overlap.6mA.signed_nonoverlap 'chr1\t1\t2\t50\nchr1\t8\t9\t-75'
check_track 6mA/strand_specific/overlap.6mA.plus 'chr1\t1\t2\t50\nchr1\t4\t5\t25'
check_track 6mA/strand_specific/overlap.6mA.minus 'chr1\t4\t5\t75\nchr1\t8\t9\t75'
check_status overlap '6mA\tok\t2\t2\t2\t1'
check_status all_overlap '6mA\tall_sites_overlap\t0\t1\t1\t1'
check_status no_coverage '6mA\tno_valid_coverage\t0\t0\t0\t0'
test -z "$(result_file 6mA/all_overlap.6mA.signed_nonoverlap.bw)"
test -z "$(find results -name 'no_coverage.*.bw')"

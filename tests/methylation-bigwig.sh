#!/usr/bin/env bash
# Run with Nextflow, modkit 0.6.4 and bigWigToBedGraph on PATH.
set -euo pipefail

project_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
test_dir="$(mktemp -d)"
trap 'rm -rf "$test_dir"' EXIT
cd "$test_dir"

printf 'chr1\t100\t6\t100\t101\nchr2\t100\t113\t100\t101\n' > reference.fa.fai
cat > pileup.bed <<'EOF'
chr1	4	5	m	4	+	4	5	255,0,0	4	25.00	1	3	0	0	0	0	0
chr1	4	5	m	4	-	4	5	255,0,0	4	75.00	3	1	0	0	0	0	0
chr1	4	5	h	4	+	4	5	255,0,0	4	50.00	2	2	0	0	0	0	0
chr1	7	8	a	0	+	7	8	255,0,0	0	0.00	0	0	0	0	0	0	1
chr1	9	10	a	4	+	9	10	255,0,0	4	0.00	0	4	0	0	0	0	0
chr2	2	3	m,CG,0	4	.	2	3	255,0,0	4	50.00	2	2	0	0	0	0	0
EOF
gzip -c pileup.bed > compressed.bed
touch empty.bed

cat > main.nf <<EOF
include { MODKIT_BEDMETHYL_BIGWIG } from '$project_dir/modules/local/modkit/bedmethyl_bigwig/main.nf'

workflow {
    main:
    fai = file('reference.fa.fai')
    MODKIT_BEDMETHYL_BIGWIG(channel.of(
        tuple([id: 'plain'], file('pileup.bed'), fai),
        tuple([id: 'gzip'], file('compressed.bed'), fai),
        tuple([id: 'empty'], file('empty.bed'), fai)
    ))

    publish:
    tracks = MODKIT_BEDMETHYL_BIGWIG.out.bigwig
}

output {
    tracks { path { record -> record[1] >> 'tracks/' } }
}
EOF

NXF_OFFLINE=true nextflow run . -output-dir results -ansi-log false

check_track() {
    bigWigToBedGraph "results/tracks/$1.bw" stdout | diff -u <(printf '%b\n' "$2") -
}
for sample in plain gzip; do
    check_track "$sample.m.plus" 'chr1\t4\t5\t25'
    check_track "$sample.m.minus" 'chr1\t4\t5\t75'
    check_track "$sample.h.plus" 'chr1\t4\t5\t50'
    check_track "$sample.a.plus" 'chr1\t9\t10\t0'
    check_track "$sample.m,CG,0.combined" 'chr2\t2\t3\t50'
done
test "$(find results/tracks -name '*.bw' | wc -l)" -eq 10

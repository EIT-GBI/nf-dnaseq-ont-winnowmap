// Long-read DNA-seq pipeline for Oxford Nanopore Technologies (ONT) data

// CPU path:
// GPU path:

include { DORADO_BASECALLER } from './modules/dorado/basecaller/main.nf'
include { DORADO_TRIM } from './modules/dorado/trim/main.nf'
include { DORADO_ALIGNER } from './modules/dorado/aligner/main.nf'
include { MERYL_COUNT } from './modules/meryl/count/main.nf'
include { MERYL_PRINT_GREATER_THAN_DISTINCT } from './modules/meryl/print_greater_than_distinct/main.nf'
include { WINNOWMAP_WINNOWMAP } from './modules/winnowmap/winnowmap/main.nf'
include { MINIMAP2_ALIGN } from './modules/minimap2/align/main.nf'
include { GUNZIP_REFERENCE } from './modules/local/gunzip_reference/main.nf'
include { SAMTOOLS_FAIDX } from './modules/samtools/faidx/main.nf'
include { SAMTOOLS_FASTQ } from './modules/samtools/fastq/main.nf'
include { SAMTOOLS_FILTER } from './modules/samtools/filter/main.nf'
include { SAMTOOLS_MERGE } from './modules/local/samtools/merge/main.nf'
include { SAMTOOLS_FLAGSTAT } from './modules/samtools/flagstat/main.nf'
include { SAMTOOLS_MODIFICATION_CODES } from './modules/local/samtools/modification_codes/main.nf'
include { NANOPLOT_NANOPLOT } from './modules/nanoplot/nanoplot/main.nf'
include { MODKIT_PILEUP } from './modules/modkit/pileup/main.nf'
include { MODKIT_PILEUP as MODKIT_PILEUP_CPG_COMBINED } from './modules/modkit/pileup/main.nf'
include { MODKIT_PILEUP as MODKIT_PILEUP_CPG_STRANDED } from './modules/modkit/pileup/main.nf'
include { MODKIT_PILEUP as MODKIT_PILEUP_6MA } from './modules/modkit/pileup/main.nf'
include { MODKIT_PREPARE_METHYLATION_TRACKS } from './modules/local/modkit/prepare_methylation_tracks/main.nf'
include { MODKIT_BEDMETHYL_BIGWIG } from './modules/modkit/bedmethyl_bigwig/main.nf'
include { MODKIT_MOTIF_SEARCH } from './modules/modkit/motif_search/main.nf'
include { SAMTOOLS_CONSENSUS } from './modules/samtools/consensus/main.nf'
include { BEDTOOLS_BIGWIG } from './modules/bedtools/bigwig/main.nf'


// Samplesheet columns: id, name, ont_r, fasta, fai. One row per (sample,
// barcode) -- a multi-barcode sample repeats id/name/fasta/fai on each row.
// Aliases: sample -> name (or id, when there is no id column), reads -> ont_r,
// reference -> fasta. fai defaults to <fasta>.fai.
// ont_r lives only on the sample record; after the fan-out each meta carries
// one read plus sample/part/n_parts.

def isAbsolutePath(path) {
    path.startsWith('/') || path ==~ /^[a-zA-Z][a-zA-Z0-9+.-]*:\/\/.*/
}

def resolvePath(value, base, what, boolean checkIfExists = true) {
    def path = "${value ?: ''}".trim()
    if (!path) {
        error "Samplesheet is missing a value for '${what}'."
    }
    if (isAbsolutePath(path)) {
        return file(path, checkIfExists: checkIfExists)
    }
    if (!base) {
        error "Samplesheet gives a relative path for '${what}' (${path}) but neither params.reference_dir nor a local samplesheet directory is available to resolve it against."
    }
    file("${base.toString().replaceAll('/+$', '')}/${path}", checkIfExists: checkIfExists)
}

def faidxFor(meta) {
    tuple(meta.fasta, meta.fai)
}

def modkitPileupInputs(samples) {
    samples.multiMap { meta, bam, bai, fasta, fai, codes ->
        bam:   tuple(meta, bam, bai)
        fasta: tuple(fasta, fai)
    }
}

def cpgPileupSamples(samples, requested) {
    samples.map { meta, bam, bai, fasta, fai, codes ->
        def detected = codes.text.readLines()
        def cpg_codes = requested.findAll { it in ['5mC', '5hmC'] && it in detected }
        cpg_codes ? tuple(meta + [cpg_codes: cpg_codes], bam, bai, fasta, fai, codes) : null
    }
}

def methylationConversionInputs(samples, combined, stranded, adenine) {
    samples.map { meta, bam, bai, fasta, fai, codes -> tuple(meta.id, [meta: meta, codes: codes, fai: fai]) }
        .mix(
            combined.map { meta, bed -> tuple(meta.id, [combined: bed]) },
            stranded.map { meta, bed -> tuple(meta.id, [stranded: bed]) },
            adenine.map { meta, bed -> tuple(meta.id, [adenine: bed]) }
        )
        .groupTuple()
        .map { id, records ->
            // A skipped pileup has no file to stage for that context.
            def sample = records.collectEntries { it }
            tuple(sample.meta, sample.codes, sample.combined ?: [], sample.stranded ?: [], sample.adenine ?: [], sample.fai)
        }
}

def methylationResultPath(result, name) {
    def folder = result.parent
    def subdir = folder.name == 'tracks' ? '' : "${folder.name}/"
    if (folder.name == 'strand_specific') {
        subdir = "${folder.parent.name}/${subdir}"
    }
    "methylation/${subdir}${name}"
}

def methylationBigwigInputs(prepared_tracks) {
    prepared_tracks.flatMap { fai, beds ->
        beds.collect { bed ->
            def folder = bed.parent.name == 'strand_specific' ? bed.parent.parent.name : bed.parent.name
            def code = [CpG_5mC: 'm', CpG_5hmC: 'h', '6mA': 'a'][folder]
            def meta = [
                id: bed.baseName,
                signed: code == 'a' && bed.baseName.endsWith('.signed_nonoverlap'),
                destination: methylationResultPath(bed, "${bed.baseName}.bw"),
            ]
            tuple(meta, bed, fai, code)
        }
    }
}

def methylationTrackResults(bigwigs, reports) {
    bigwigs
        .map { meta, bigwig -> tuple(bigwig, meta.destination) }
        .mix(reports.flatMap { files ->
            files.collect { result -> tuple(result, methylationResultPath(result, result.name)) }
        })
}

// Sample-level meta: drops the per-barcode fields.
def sampleMeta(meta) {
    meta.subMap(['name', 'fasta', 'fai', 'platform', 'preset', 'n_parts']) + [id: meta.sample]
}

def compressedReferenceInputs(samples) {
    def by_compression = samples.branch { meta ->
        compressed: meta.fasta.name ==~ /(?i).*\.(gz|gzip|bgz|bgzf)/
        plain:      true
    }
    def compressed = by_compression.compressed
        .map { meta -> tuple(meta.fasta.toUriString(), meta) }
    def references = compressed
        .unique { uri, _meta -> uri }
        .map { uri, meta -> tuple([id: meta.fasta.baseName, uri: uri], meta.fasta) }

    [references: references, compressed: compressed, plain: by_compression.plain]
}

def samplesWithUncompressedReferences(reference_inputs, decompressed_references) {
    def fasta_by_reference = decompressed_references
        .map { meta, fasta -> tuple(meta.uri, fasta) }

    reference_inputs.compressed
        .combine(fasta_by_reference, by: 0)
        .map { _uri, meta, fasta ->
            // Index the staged FASTA using its own byte offsets.
            meta + [fasta: fasta, fai: file("${fasta.toUriString()}.fai")]
        }
        .mix(reference_inputs.plain)
}

def faidxInputs(samples) {
    def samples_by_index = samples.branch { meta ->
        existing: meta.fai.exists()
        missing:  true
    }
    def missing = samples_by_index.missing
        .map { meta -> tuple(meta.fasta.toUriString(), meta) }

    // Generate one index per full reference path.
    def references = missing
        .unique { uri, _meta -> uri }
        .map { uri, meta -> tuple([id: meta.fasta.baseName, uri: uri], meta.fasta) }

    [references: references, missing: missing, existing: samples_by_index.existing]
}

def readsWithIndexes(index_inputs, generated_indexes) {
    def indexes_by_reference = generated_indexes
        .map { meta, fai -> tuple(meta.uri, fai) }

    index_inputs.missing
        .combine(indexes_by_reference, by: 0)
        .map { _uri, meta, fai -> meta + [fai: fai] }
        .mix(index_inputs.existing)
        .flatMap { meta ->
            // Multi-barcode samples use numbered IDs until their reads are merged.
            meta.ont_r.withIndex().collect { read, i ->
                def part_meta = meta.subMap(['name', 'fasta', 'fai', 'platform', 'preset', 'n_parts']) +
                    [id: meta.n_parts > 1 ? "${meta.id}_${i + 1}" : meta.id, sample: meta.id]
                tuple(part_meta, read)
            }
        }
}

def merylReferences(samples, alignment) {
    samples
        .map { meta -> meta.fasta }
        .unique { fasta -> fasta.toUriString() }
        .map { fasta ->
            tuple([id: fasta.baseName, fasta: fasta,
                   kmer_size: alignment.kmer_size,
                   distinct: alignment.distinct], fasta)
        }
}

def winnowmapInputs(reads, repetitive_kmers) {
    def kmers_by_reference = repetitive_kmers
        .map { meta, kmers -> tuple(meta.fasta.toUriString(), meta.fasta, kmers) }

    reads
        .map { meta, fastq -> tuple(meta.fasta.toUriString(), meta, fastq) }
        .combine(kmers_by_reference, by: 0)
        .multiMap { _uri, meta, fastq, fasta, kmers ->
            reads: tuple(meta, fastq)
            reference: tuple(fasta, kmers)
        }
}


workflow {

    main:
    // Parameter validation
    if (!(params.alignment.tool in ['dorado', 'minimap2', 'winnowmap'])) {
        error "Invalid alignment tool: ${params.alignment.tool}. Must be 'dorado', 'minimap2' or 'winnowmap'."
    }

    if (!params.samplesheet) {
        error "params.samplesheet is required."
    }
    samplesheet_ch = channel.fromPath(params.samplesheet, checkIfExists: true)

    // Relative reads resolve against the samplesheet, references against
    // reference_dir.
    def sheet_dir = file(params.samplesheet).parent
    def ref_base  = params.reference_dir ?: sheet_dir

    rows_ch = samplesheet_ch
        .splitCsv(header: true)
        // drop entirely blank rows (trailing ",," lines are common in exported CSVs)
        .filter { row -> row.values().any { v -> v?.toString()?.trim() } }
        .map { row ->
            def id    = row.id?.trim()    ?: row.sample?.trim()
            def reads = row.ont_r?.trim() ?: row.reads?.trim()
            def ref   = row.fasta?.trim() ?: row.reference?.trim()
            if (!id || !reads || !ref) {
                error "Samplesheet needs the columns id,name,ont_r,fasta,fai -- or the older sample,reads,reference -- with one row per barcode. Got: ${row.keySet().join(',')}."
            }
            def fasta = resolvePath(ref, ref_base, "fasta (sample ${id})")
            def fai = row.fai?.trim()
                ? resolvePath(row.fai, ref_base, "fai (sample ${id})", false)
                : file("${fasta.toUriString()}.fai")

            def info = [
                name:     row.name?.trim() ?: row.sample?.trim() ?: id,
                fasta:    fasta,
                fai:      fai,
                platform: row.platform?.trim() ?: 'ONT',
                preset:   'map-ont',
            ]
            tuple(id, info, resolvePath(reads, sheet_dir, "ont_r (sample ${id})"))
        }

    // One record per sample. Reads are sorted by full path, not basename: in the
    // usual ONT layout every part is called reads.fastq.gz and only the
    // barcodeNN directory tells them apart.
    sample_ch = rows_ch
        .groupTuple()
        .map { id, infos, reads ->
            if (infos.any { info -> info != infos[0] }) {
                error "Samplesheet rows for sample '${id}' disagree on name/fasta/fai/platform -- every barcode row of a sample must repeat the same values."
            }
            def sorted = reads.sort { a, b -> a.toUriString() <=> b.toUriString() }
            // bare map, not tuple(): a one-element tuple arrives as a List,
            // where meta.ont_r is a Groovy spread and nests the read list
            infos[0] + [id: id, ont_r: sorted, n_parts: sorted.size()]
        }

    reference_in = compressedReferenceInputs(sample_ch)
    GUNZIP_REFERENCE(reference_in.references)
    prepared_samples = samplesWithUncompressedReferences(reference_in, GUNZIP_REFERENCE.out.fasta)

    index_in = faidxInputs(prepared_samples)
    SAMTOOLS_FAIDX(index_in.references)
    reads_ch = readsWithIndexes(index_in, SAMTOOLS_FAIDX.out.fai)

    // Declared up front so publish: can name them even when a branch is off.
    ch_basecalled = channel.empty()
    ch_trimmed    = channel.empty()
    ch_filtered   = channel.empty()
    ch_consensus  = channel.empty()
    ch_bigwig     = channel.empty()
    ch_bedmethyl  = channel.empty()
    ch_methylation_bigwig = channel.empty()
    ch_motifs     = channel.empty()

    if (params.basecalling.redo) {
        DORADO_BASECALLER(reads_ch, params.basecalling.model)
        ubam_ch       = DORADO_BASECALLER.out.ubam
        ch_basecalled = DORADO_BASECALLER.out.ubam
    }
    else {
        ubam_ch = reads_ch
    }

    if (params.trim.enabled) {
        DORADO_TRIM(ubam_ch)
        trimmed_ch = DORADO_TRIM.out.ubam
        ch_trimmed = DORADO_TRIM.out.ubam
    }
    else {
        trimmed_ch = ubam_ch
    }

    // Preserve modified-base tags in FASTQ comments for the CPU aligners.
    if (params.alignment.tool in ['minimap2', 'winnowmap']) {
        SAMTOOLS_FASTQ(trimmed_ch)
    }

    // Alignment. All tools emit tuple(meta, bam, bai).
    if (params.alignment.tool == 'dorado') {
        aln_in = trimmed_ch.multiMap { meta, reads ->
            reads: tuple(meta, reads)
            fasta: faidxFor(meta)
        }
        DORADO_ALIGNER(aln_in.reads, aln_in.fasta)
        aligned_ch = DORADO_ALIGNER.out.bam
    }
    else if (params.alignment.tool == 'winnowmap') {
        references_ch = merylReferences(prepared_samples, params.alignment)
        MERYL_COUNT(references_ch)
        MERYL_PRINT_GREATER_THAN_DISTINCT(MERYL_COUNT.out.database)

        aln_in = winnowmapInputs(
            SAMTOOLS_FASTQ.out.reads,
            MERYL_PRINT_GREATER_THAN_DISTINCT.out.repetitive_kmers
        )
        WINNOWMAP_WINNOWMAP(aln_in.reads, aln_in.reference)
        aligned_ch = WINNOWMAP_WINNOWMAP.out.bam
    }
    else {
        // minimap2 cannot read BAM. ext.args carries -T MM,ML here and -y on
        // the aligner, so modified-base tags survive the round trip.
        aln_in = SAMTOOLS_FASTQ.out.reads.multiMap { meta, reads ->
            reads: tuple(meta, reads)
            fasta: faidxFor(meta)
        }
        MINIMAP2_ALIGN(aln_in.reads, aln_in.fasta)
        aligned_ch = MINIMAP2_ALIGN.out.bam
    }

    if (params.filter.enabled) {
        SAMTOOLS_FILTER(aligned_ch.map { meta, bam, _bai -> tuple(meta, bam) })
        parts_ch    = SAMTOOLS_FILTER.out.filtered
        ch_filtered = SAMTOOLS_FILTER.out.filtered
    }
    else {
        parts_ch = aligned_ch
    }

    // Merge the parts back: one BAM per sample from here on. Single-part
    // samples skip the merge and only shed their per-part meta fields.
    bam_parts = parts_ch.branch { meta, _bam, _bai ->
        single: meta.n_parts == 1
        multi:  true
    }

    // groupKey releases a sample as soon as its own barcodes are done
    merge_in = bam_parts.multi
        .map { meta, bam, _bai -> tuple(groupKey(meta.sample, meta.n_parts), sampleMeta(meta), bam) }
        .groupTuple()
        .map { _key, metas, bams -> tuple(metas[0], bams.sort { a, b -> a.name <=> b.name }) }

    SAMTOOLS_MERGE(merge_in)

    bam_ch = bam_parts.single
        .map { meta, bam, bai -> tuple(sampleMeta(meta), bam, bai) }
        .mix(SAMTOOLS_MERGE.out.bam)

    // The merged BAM is published alongside the parts it was built from rather
    // than in a folder of its own.
    ch_aligned = aligned_ch
    if (params.filter.enabled) {
        ch_filtered = ch_filtered.mix(SAMTOOLS_MERGE.out.bam)
    }
    else {
        ch_aligned = ch_aligned.mix(SAMTOOLS_MERGE.out.bam)
    }

    // QC 
    SAMTOOLS_FLAGSTAT(bam_ch.map {meta, bam, _bai -> tuple(meta, bam) })

    // Coverage track, post-merge so a multi-barcode sample gets one track.
    if (params.bigwig?.enabled) {
        bigwig_in = bam_ch.multiMap { meta, bam, bai ->
            bam:   tuple(meta, bam, bai)
            fasta: faidxFor(meta)
        }
        BEDTOOLS_BIGWIG(bigwig_in.bam, bigwig_in.fasta)
        ch_bigwig = BEDTOOLS_BIGWIG.out.bigwig
    }

    // NANOPLOT_NANOPLOT(bam_ch)

    // Consensus straight from the pileup, no variant calling. ext.args has -a,
    // so sub-threshold positions become N rather than inheriting the reference.
    if (params.consensus?.enabled) {
        SAMTOOLS_CONSENSUS(bam_ch.map { meta, bam, _bai -> tuple(meta, bam) })
        ch_consensus = SAMTOOLS_CONSENSUS.out.fasta
    }

    // Pileup uses MM/ML tags from the input BAM or a modified-base calling run.
    if (params.methylation?.enabled) {
        def requested = params.methylation.modifications?.tokenize()?.unique()
        if (!requested || requested.any { !(it in ['5mC', '5hmC', '6mA']) }) {
            error "methylation.modifications must be a space-separated selection of 5mC, 5hmC and 6mA."
        }

        SAMTOOLS_MODIFICATION_CODES(bam_ch.map { meta, bam, bai -> tuple(meta, bam) })
        codes_by_sample = SAMTOOLS_MODIFICATION_CODES.out.codes.map { meta, codes -> tuple(meta.id, codes) }
        track_inputs = bam_ch.map { meta, bam, bai -> tuple(meta.id, meta, bam, bai) }
            .join(codes_by_sample)
            .map { id, meta, bam, bai, codes -> tuple(meta, bam, bai, meta.fasta, meta.fai, codes) }
        cpg_inputs = modkitPileupInputs(cpgPileupSamples(track_inputs, requested))
        MODKIT_PILEUP_CPG_COMBINED(cpg_inputs.bam, cpg_inputs.fasta)
        MODKIT_PILEUP_CPG_STRANDED(cpg_inputs.bam, cpg_inputs.fasta)

        adenine_inputs = modkitPileupInputs(
            track_inputs.filter { meta, bam, bai, fasta, fai, codes ->
                '6mA' in requested && codes.text.readLines().contains('6mA')
            }
        )
        MODKIT_PILEUP_6MA(adenine_inputs.bam, adenine_inputs.fasta)

        conversion_inputs = methylationConversionInputs(
            track_inputs,
            MODKIT_PILEUP_CPG_COMBINED.out.bedmethyl,
            MODKIT_PILEUP_CPG_STRANDED.out.bedmethyl,
            MODKIT_PILEUP_6MA.out.bedmethyl
        )
        MODKIT_PREPARE_METHYLATION_TRACKS(conversion_inputs, requested)
        MODKIT_BEDMETHYL_BIGWIG(methylationBigwigInputs(MODKIT_PREPARE_METHYLATION_TRACKS.out.track_inputs))
        ch_methylation_bigwig = methylationTrackResults(
            MODKIT_BEDMETHYL_BIGWIG.out.bigwig,
            MODKIT_PREPARE_METHYLATION_TRACKS.out.reports
        )

        // Keep the unrestricted bedMethyl for existing analyses and motif search.
        pileup_in = modkitPileupInputs(
            track_inputs.filter { meta, bam, bai, fasta, fai, codes -> codes.text.readLines().contains('any') }
        )
        MODKIT_PILEUP(pileup_in.bam, pileup_in.fasta)
        ch_bedmethyl = MODKIT_PILEUP.out.bedmethyl
        if (params.methylation?.motif_search) {
            motif_in = MODKIT_PILEUP.out.bedmethyl.multiMap { meta, bed ->
                bed:   tuple(meta, bed)
                fasta: faidxFor(meta)
            }
            MODKIT_MOTIF_SEARCH(motif_in.bed, motif_in.fasta)
            ch_motifs = MODKIT_MOTIF_SEARCH.out.motifs
        }
    }

    publish:
    basecalled  = ch_basecalled
    trimmed    = ch_trimmed
    aligned    = ch_aligned
    filtered   = ch_filtered
    flagstat   = SAMTOOLS_FLAGSTAT.out.flagstat
    consensus  = ch_consensus
    bigwig     = ch_bigwig
    bedmethyl  = ch_bedmethyl
    methylation_bigwig = ch_methylation_bigwig
    motifs     = ch_motifs
}

// Publish only the result files after each tuple's metadata map.
output {
    basecalled { path { record -> record.drop(1) >> 'basecalled/' } }
    trimmed    { path { record -> record.drop(1) >> 'trimmed/' } }
    aligned    { path { record -> record.drop(1) >> 'aligned/' } }
    filtered   { path { record -> record.drop(1) >> 'filtered/' } }
    flagstat   { path { record -> record.drop(1) >> 'qc/flagstat/' } }
    consensus  { path { record -> record.drop(1) >> 'consensus/' } }
    bigwig     { path { record -> record.drop(1) >> 'bigwig/' } }
    bedmethyl  { path { record -> record.drop(1) >> 'methylation/' } }
    methylation_bigwig { path { record -> record[0] >> record[1] } }
    motifs     { path { record -> record.drop(1) >> 'methylation/motifs/' } }
}

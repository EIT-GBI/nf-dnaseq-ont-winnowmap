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
include { SAMTOOLS_PREPARE_DMR_BEDMETHYL } from './modules/local/samtools/prepare_dmr_bedmethyl/main.nf'
include { SAMTOOLS_VALIDATE_MERGED_BAM } from './modules/local/samtools/validate_merged_bam/main.nf'
include { SAMTOOLS_INDEX_MOTIF_PILEUP } from './modules/local/samtools/index_motif_pileup/main.nf'
include { NANOPLOT_NANOPLOT } from './modules/nanoplot/nanoplot/main.nf'
include { MODKIT_PILEUP } from './modules/modkit/pileup/main.nf'
include { MODKIT_PILEUP as MODKIT_PILEUP_CPG_COMBINED } from './modules/modkit/pileup/main.nf'
include { MODKIT_PILEUP as MODKIT_PILEUP_CPG_STRANDED } from './modules/modkit/pileup/main.nf'
include { MODKIT_PILEUP as MODKIT_PILEUP_6MA } from './modules/modkit/pileup/main.nf'
include { MODKIT_PREPARE_METHYLATION_TRACKS } from './modules/local/modkit/prepare_methylation_tracks/main.nf'
include { MODKIT_BEDMETHYL_BIGWIG } from './modules/local/modkit/compressed_bedmethyl_bigwig/main.nf'
include { MODKIT_MOTIF_SEARCH } from './modules/local/modkit/indexed_motif_search/main.nf'
include { MODKIT_DMR_PAIR } from './modules/modkit/dmr_pair/main.nf'
include { COMPRESS_DMR } from './modules/local/compress_dmr/main.nf'
include { BEDTOOLS_6MA_DIFFERENCE } from './modules/local/bedtools/6ma_difference/main.nf'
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
            def name = bed.name - ~/\.bed\.gz$/
            def meta = [
                id: name,
                signed: code == 'a' && name.endsWith('.signed_nonoverlap'),
                destination: methylationResultPath(bed, "${name}.bw"),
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

def dmrComparisons(csv, samples) {
    def rows = channel.fromPath(csv, checkIfExists: true, glob: false)
        .splitCsv(header: true)
        .filter { row -> row.values().any { it?.toString()?.trim() } }
        .toList()
        .map { [rows: it] }

    rows.combine(samples.toList().map { [samples: it] }).map { table, input ->
        if (!table.rows) {
            error 'The DMR comparisons CSV must contain at least one comparison.'
        }
        def samples_by_id = input.samples.collectEntries { [(it.id): it] }
        def comparisons = [] as Set
        def sample_ids = [] as Set
        def pairs = table.rows.collect { row ->
            if (!row.keySet().containsAll(['comparison', 'sample_a', 'sample_b'])) {
                error 'The DMR comparisons CSV requires comparison,sample_a,sample_b columns.'
            }
            def id = row.comparison?.trim()
            def sample_a = row.sample_a?.trim()
            def sample_b = row.sample_b?.trim()
            if (!(id ==~ /[A-Za-z0-9][A-Za-z0-9._-]*/) || !comparisons.add(id)) {
                error "Invalid or duplicate DMR comparison ID '${id}'. Use a unique name with letters, numbers, dots, underscores or hyphens."
            }
            [sample_a, sample_b].each { sample ->
                if (!samples_by_id.containsKey(sample)) {
                    error "DMR comparison '${id}' refers to unknown sample ID '${sample ?: ''}'."
                }
            }
            if (sample_a == sample_b) {
                error "DMR comparison '${id}' must specify two distinct sample IDs."
            }
            if (samples_by_id[sample_a].fasta != samples_by_id[sample_b].fasta) {
                error "DMR comparison '${id}' requires the same reference FASTA for '${sample_a}' and '${sample_b}'."
            }
            sample_ids.addAll([sample_a, sample_b])
            [id: id, sample_a: sample_a, sample_b: sample_b]
        }
        [pairs: pairs, sample_ids: sample_ids]
    }
}

def selectDmrSamples(samples, comparisons) {
    samples.map { [record: it] }
        .combine(comparisons)
        .filter { sample, selection -> selection.sample_ids.contains(sample.record[0].id) }
        .map { sample, selection -> sample.record }
}

def dmrPairInputs(comparisons, indexed, regions) {
    def bedmethyl_by_sample = indexed.toList().map { records ->
        records.collectEntries { meta, bed, tbi -> [(meta.id): [fasta: meta.fasta, bed: bed, index: tbi]] }
    }
    comparisons.combine(bedmethyl_by_sample).flatMap { selection, beds ->
        selection.pairs.findAll { beds.containsKey(it.sample_a) && beds.containsKey(it.sample_b) }.collect { pair ->
            def control = beds[pair.sample_a]
            def experiment = beds[pair.sample_b]
            tuple(pair + regions, control.bed, control.index, experiment.bed, experiment.index, control.fasta)
        }
    }.multiMap { meta, bed_a, index_a, bed_b, index_b, fasta ->
        pair: tuple(meta, bed_a, index_a, bed_b, index_b)
        fasta: fasta
    }
}

def differenceInputs(comparisons, prepared, indexed, statistics) {
    def by_sample = prepared.toList().map { records ->
        records.collectEntries { meta, report, bed ->
            def status = bed ? 'ok' : report.readLines()
                .find { it.startsWith('6mA\tunstranded\t') }?.split('\t')?.getAt(2)
            [(meta.id): [bed: bed, status: status ?: 'no_valid_coverage', fai: meta.fai]]
        }
    }
    def ready = indexed.toList().map { records -> [ids: records.collect { it[0].id }.toSet()] }
    def scored = statistics.toList().map { records ->
        records.collectEntries { meta, bed -> [(meta.id): bed.size() ? 'ok' : 'empty_result'] }
    }
    comparisons.combine(by_sample).combine(ready).combine(scored).flatMap { selection, samples, inputs, stats ->
        selection.pairs.collect { pair ->
            def control = samples[pair.sample_a]
            def experiment = samples[pair.sample_b]
            def meta = pair + [
                control_status: control.status,
                experiment_status: experiment.status,
                dmr_status: inputs.ids.containsAll([pair.sample_a, pair.sample_b])
                    ? (stats[pair.id] ?: 'skipped_insufficient_data') : 'skipped_no_usable_6mA',
            ]
            tuple(meta, control.bed, experiment.bed, control.fai)
        }
    }
}

def removeIntermediateBams(validated, intermediates, outdir, bam_sets) {
    def by_sample = intermediates
        .filter { meta, bam, bai -> meta.n_parts > 1 }
        .map { meta, bam, bai -> tuple(groupKey(meta.sample, meta.n_parts * bam_sets), [bam, bai]) }
        .groupTuple()
        .map { key, parts -> tuple(key.getGroupTarget(), parts) }
    validated.map { meta, stamp -> tuple(meta.id, stamp) }
        .join(by_sample)
        .subscribe { id, stamp, parts ->
            parts.flatten().each { path ->
                ['aligned', 'filtered'].each { folder ->
                    def published = outdir.resolve(folder).resolve(path.name)
                    if (java.nio.file.Files.isSymbolicLink(published) && java.nio.file.Files.exists(published)
                        && java.nio.file.Files.isSameFile(published, path)) {
                        java.nio.file.Files.deleteIfExists(published)
                    }
                }
                java.nio.file.Files.deleteIfExists(path)
            }
        }
}

def dmrRegions(value) {
    if (!value) {
        return [:]
    }
    def regions = file(value, checkIfExists: true).toRealPath()
    // The shared process accepts the BED through ext.args. Hash it as task metadata.
    def digest = java.security.MessageDigest.getInstance('SHA-256')
    regions.withInputStream { stream ->
        new java.security.DigestInputStream(stream, digest).transferTo(java.io.OutputStream.nullOutputStream())
    }
    [regions_bed: regions.toString(), regions_sha256: digest.digest().encodeHex().toString()]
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
    ch_aligned    = channel.empty()
    ch_filtered   = channel.empty()
    ch_consensus  = channel.empty()
    ch_bigwig     = channel.empty()
    ch_bedmethyl  = channel.empty()
    ch_methylation_bigwig = channel.empty()
    ch_adenine    = channel.empty()
    ch_dmr        = channel.empty()
    ch_difference = channel.empty()
    ch_motifs     = channel.empty()

    if (params.basecalling.redo) {
        DORADO_BASECALLER(reads_ch, params.basecalling.model)
        ubam_ch       = DORADO_BASECALLER.out.ubam
    }
    else {
        ubam_ch = reads_ch
    }

    if (params.trim.enabled) {
        DORADO_TRIM(ubam_ch)
        trimmed_ch = DORADO_TRIM.out.ubam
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

    if (params.filter.enabled) {
        ch_filtered = bam_ch
    }
    else {
        ch_aligned = bam_ch
    }

    SAMTOOLS_FLAGSTAT(bam_ch.map { meta, bam, bai -> tuple(meta, bam) })

    if (params.keep_intermediate_bams?.toString() == 'false') {
        // Only filtering and merging consume per-part BAMs. Both have completed
        // for this sample once the merge result can be validated.
        SAMTOOLS_VALIDATE_MERGED_BAM(SAMTOOLS_MERGE.out.bam)
        intermediates = params.filter.enabled ? aligned_ch.mix(parts_ch) : aligned_ch
        validated = SAMTOOLS_VALIDATE_MERGED_BAM.out.validated
            .join(SAMTOOLS_FLAGSTAT.out.flagstat)
            .map { meta, stamp, stats -> tuple(meta, stamp) }
        removeIntermediateBams(
            validated, intermediates, workflow.outputDir,
            params.filter.enabled ? 2 : 1
        )
    }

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

    def methylation_enabled = params.methylation?.enabled
    def dmr_enabled = params.dmr?.enabled
    def strand_specific = methylation_enabled && params.methylation.strand_specific?.toString() == 'true'
    def signed_nonoverlap = methylation_enabled && params.methylation.signed_nonoverlap?.toString() == 'true'
    def unrestricted_pileup = params.methylation.unrestricted_pileup?.toString() == 'true'
    if (dmr_enabled && !params.dmr.comparisons) {
        error 'dmr.comparisons is required when DMR is enabled.'
    }
    def comparisons = dmr_enabled ? dmrComparisons(params.dmr.comparisons, sample_ch) : null
    def regions = dmr_enabled ? dmrRegions(params.dmr.regions_bed) : [:]

    // Pileup uses MM/ML tags from the input BAM or a modified-base calling run.
    if (methylation_enabled || dmr_enabled) {
        def requested = methylation_enabled ? params.methylation.modifications?.tokenize()?.unique() : []
        if (methylation_enabled && (!requested || requested.any { !(it in ['5mC', '5hmC', '6mA']) })) {
            error "methylation.modifications must be a space-separated selection of 5mC, 5hmC and 6mA."
        }

        analysis_bams = methylation_enabled ? bam_ch : selectDmrSamples(bam_ch, comparisons)
        SAMTOOLS_MODIFICATION_CODES(analysis_bams.map { meta, bam, bai -> tuple(meta, bam) })
        codes_by_sample = SAMTOOLS_MODIFICATION_CODES.out.codes.map { meta, codes -> tuple(meta.id, codes) }
        track_inputs = analysis_bams.map { meta, bam, bai -> tuple(meta.id, meta, bam, bai) }
            .join(codes_by_sample)
            .map { id, meta, bam, bai, codes -> tuple(meta, bam, bai, meta.fasta, meta.fai, codes) }
        adenine_samples = track_inputs
        if (!('6mA' in requested)) {
            adenine_samples = dmr_enabled ? selectDmrSamples(track_inputs, comparisons) : channel.empty()
        }
        adenine_inputs = modkitPileupInputs(
            adenine_samples.filter { meta, bam, bai, fasta, fai, codes ->
                codes.text.readLines().contains('6mA')
            }
        )
        MODKIT_PILEUP_6MA(adenine_inputs.bam, adenine_inputs.fasta)
        ch_adenine = MODKIT_PILEUP_6MA.out.bedmethyl

        if (methylation_enabled) {
            cpg_inputs = modkitPileupInputs(cpgPileupSamples(track_inputs, requested))
            MODKIT_PILEUP_CPG_COMBINED(cpg_inputs.bam, cpg_inputs.fasta)
            if (strand_specific) {
                MODKIT_PILEUP_CPG_STRANDED(cpg_inputs.bam, cpg_inputs.fasta)
            }
        }

        conversion_inputs = methylationConversionInputs(
            track_inputs,
            methylation_enabled ? MODKIT_PILEUP_CPG_COMBINED.out.bedmethyl : channel.empty(),
            strand_specific ? MODKIT_PILEUP_CPG_STRANDED.out.bedmethyl : channel.empty(),
            MODKIT_PILEUP_6MA.out.bedmethyl
        )
        MODKIT_PREPARE_METHYLATION_TRACKS(
            conversion_inputs, requested, dmr_enabled ? comparisons.map { it.sample_ids }.first() : [],
            strand_specific, signed_nonoverlap
        )
        MODKIT_BEDMETHYL_BIGWIG(methylationBigwigInputs(MODKIT_PREPARE_METHYLATION_TRACKS.out.track_inputs)
            .filter { meta, bed, fai, code -> code != 'a' || '6mA' in requested })
        ch_methylation_bigwig = methylationTrackResults(
            MODKIT_BEDMETHYL_BIGWIG.out.bigwig,
            MODKIT_PREPARE_METHYLATION_TRACKS.out.reports
        )

        if (methylation_enabled && (unrestricted_pileup || params.methylation.motif_search)) {
            pileup_in = modkitPileupInputs(
                track_inputs.filter { meta, bam, bai, fasta, fai, codes -> codes.text.readLines().contains('any') }
            )
            MODKIT_PILEUP(pileup_in.bam, pileup_in.fasta)
            ch_bedmethyl = MODKIT_PILEUP.out.bedmethyl
            if (params.methylation?.motif_search) {
                SAMTOOLS_INDEX_MOTIF_PILEUP(MODKIT_PILEUP.out.bedmethyl)
                motif_in = MODKIT_PILEUP.out.bedmethyl
                    .join(SAMTOOLS_INDEX_MOTIF_PILEUP.out.index)
                    .multiMap { meta, bed, tbi ->
                        bed:   tuple(meta, bed, tbi)
                        fasta: faidxFor(meta)
                    }
                MODKIT_MOTIF_SEARCH(motif_in.bed, motif_in.fasta)
                ch_motifs = MODKIT_MOTIF_SEARCH.out.motifs
            }
        }

        if (dmr_enabled) {
            SAMTOOLS_PREPARE_DMR_BEDMETHYL(selectDmrSamples(MODKIT_PILEUP_6MA.out.bedmethyl, comparisons))
            dmr_in = dmrPairInputs(comparisons, SAMTOOLS_PREPARE_DMR_BEDMETHYL.out.indexed, regions)
            MODKIT_DMR_PAIR(dmr_in.pair, dmr_in.fasta, 'A')
            COMPRESS_DMR(MODKIT_DMR_PAIR.out.dmr)
            ch_dmr = COMPRESS_DMR.out.dmr
            BEDTOOLS_6MA_DIFFERENCE(differenceInputs(
                comparisons, MODKIT_PREPARE_METHYLATION_TRACKS.out.sixma,
                SAMTOOLS_PREPARE_DMR_BEDMETHYL.out.indexed, MODKIT_DMR_PAIR.out.dmr
            ))
            ch_difference = BEDTOOLS_6MA_DIFFERENCE.out.result
        }
    }

    publish:
    aligned    = ch_aligned
    filtered   = ch_filtered
    flagstat   = SAMTOOLS_FLAGSTAT.out.flagstat
    consensus  = ch_consensus
    bigwig     = ch_bigwig
    bedmethyl  = ch_bedmethyl
    adenine    = ch_adenine
    methylation_bigwig = ch_methylation_bigwig
    dmr        = ch_dmr
    difference = ch_difference
    motifs     = ch_motifs
}

// Publish only the result files after each tuple's metadata map.
output {
    aligned    { path { record -> record.drop(1) >> 'aligned/' } }
    filtered   { path { record -> record.drop(1) >> 'filtered/' } }
    flagstat   { path { record -> record.drop(1) >> 'qc/flagstat/' } }
    consensus  { path { record -> record.drop(1) >> 'consensus/' } }
    bigwig     { path { record -> record.drop(1) >> 'bigwig/' } }
    bedmethyl  { path { record -> record[1] >> "methylation/${record[1].name}.gz" } }
    adenine    { path { record -> record[1] >> "methylation/6mA/${record[0].id}.6mA.genome_wide.bedmethyl.bed.gz" } }
    methylation_bigwig { path { record -> record[0] >> record[1] } }
    dmr        { path { record -> record[1] >> "methylation/dmr/${record[0].id}/" } }
    difference { path { record -> record.drop(1).flatten() >> "methylation/dmr/${record[0].id}/" } }
    motifs     { path { record -> record.drop(1) >> 'methylation/motifs/' } }
}

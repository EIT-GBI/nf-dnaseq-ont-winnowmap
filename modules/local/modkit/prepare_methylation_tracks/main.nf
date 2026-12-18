process MODKIT_PREPARE_METHYLATION_TRACKS {
    tag "${meta.id}"

    input:
    tuple val(meta), path(codes, stageAs: 'modifications.txt'),
        path(cpg_combined, stageAs: 'cpg.combined.bed'), path(cpg_stranded, stageAs: 'cpg.stranded.bed'),
        path(adenine, stageAs: 'adenine.bed'), val(fai)
    val requested
    val dmr_samples
    val strand_specific
    val signed_nonoverlap

    output:
    path 'tracks/**', type: 'file', arity: '1..*', emit: reports
    tuple val(fai), path('track_inputs/**/*.bed.gz', arity: '0..*'), emit: track_inputs
    tuple val(meta), path('tracks/*.methylation_status.tsv'),
        path('track_inputs/6mA/*.unstranded.bed.gz', arity: '0..*'), emit: sixma

    script:
    def sample = meta.id.toString().replace("'", "'\"'\"'")
    def marks = dmr_samples.contains(meta.id) ? (requested + ['6mA']).unique() : requested
    """
    prepare_methylation_tracks.sh '${sample}' ${strand_specific} ${signed_nonoverlap} ${'6mA' in requested} ${marks.join(' ')}
    """

    stub:
    def marks = dmr_samples.contains(meta.id) ? (requested + ['6mA']).unique() : requested
    """
    mkdir -p tracks
    touch "tracks/${meta.id}.methylation_status.tsv"
    for mark in ${marks.join(' ')}; do
        case "\$mark" in
            6mA) name=6mA; main=unstranded ;;
            *) name="CpG_\$mark"; main=combined ;;
        esac
        folder="track_inputs/\$name"
        prefix="${meta.id}.\$name"
        mkdir -p "\$folder"
        touch "\$folder/\$prefix.\$main.bed.gz"
        if [[ '${strand_specific}' == true && ( "\$mark" != 6mA || '${'6mA' in requested}' == true ) ]]; then
            mkdir -p "\$folder/strand_specific"
            touch "\$folder/strand_specific/\$prefix.plus.bed.gz" "\$folder/strand_specific/\$prefix.minus.bed.gz"
        fi
        if [[ "\$mark" == 6mA && '${signed_nonoverlap}' == true && '${'6mA' in requested}' == true ]]; then
            touch "\$folder/\$prefix.signed_nonoverlap.bed.gz"
        fi
    done
    """
}

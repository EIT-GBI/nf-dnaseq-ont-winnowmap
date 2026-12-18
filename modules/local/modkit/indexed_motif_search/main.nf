// Modkit 0.6.4 needs the Tabix index next to a compressed motif-search input.
process MODKIT_MOTIF_SEARCH {
    tag "${meta.id}"

    input:
    tuple val(meta), path(bed, stageAs: 'pileup.bed.gz'), path(index, stageAs: 'pileup.bed.gz.tbi')
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), path("${meta.id}.motifs.tsv"), emit: motifs
    path "${meta.id}.modkit_motif_search.log", emit: log

    script:
    def args = task.ext.args ?: ''
    """
    modkit motif search \\
        ${args} -i "${bed}" -r "${fasta}" -o "${meta.id}.motifs.tsv" \\
        --threads ${task.cpus} --log-filepath "${meta.id}.modkit_motif_search.log"
    """

    stub:
    """
    touch "${meta.id}.motifs.tsv" "${meta.id}.modkit_motif_search.log"
    """
}

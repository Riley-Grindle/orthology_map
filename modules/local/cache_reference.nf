// Persist a reference species' REF_TRANSDECODER output (peptide fasta +
// gtf) into params.reference_cache_dir so future runs -- any query species,
// any project -- can reuse it instead of recomputing the whole
// GTF_2_GENETX_MAP -> TRANSDECODER_LONGORF -> HMMER_HMMSCAN ->
// TRANSDECODER_PREDICT chain. HMMER_HMMSCAN's Pfam domain scan is by far
// the dominant cost here (~16 CPU-hours for a single mouse-sized reference
// in testing, versus minutes for every other reference-side step measured),
// so this is the single highest-value thing to cache.
//
// Only called (see workflows/orthologymap.nf) for references that weren't
// already found cached at task-graph-build time; the .complete marker
// (touched last, after both real files are safely copied) is what the
// branch check in orthologymap.nf looks for, so a run killed mid-copy never
// gets mistaken for a valid cache entry on a later run.

process CACHE_REFERENCE {
    tag "${meta.id}"
    label 'process_single'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/ubuntu:20.04' :
        'biocontainers/python:3.9--1' }"

    input:
    tuple val(meta), path(pep), path(gtf)
    val cache_dir

    output:
    val true, emit: done

    when:
    task.ext.when == null || task.ext.when

    script:
    def dest = "${cache_dir}/${meta.id}/transdecoder"
    """
    mkdir -p ${dest}
    cp ${pep} ${dest}/${meta.id}.final.transdecoder.pep.fasta
    cp ${gtf} ${dest}/${meta.id}.gtf
    touch ${dest}/.complete
    """

    stub:
    """
    true
    """
}

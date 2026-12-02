
// Supplementary i-ADHoRe gene pairs derived from TreeGrafter+PANTHER12
// orthology calls (bin/treegrafter_synteny_pairs.py), to recover synteny
// anchor points for divergent-but-phylogenetically-confirmed orthologs
// DIAMOND's all-vs-all blast alone scores too low to include (e.g.
// zebrafish/mouse Esrrb). Purely additive: IADHORE appends this process's
// output onto its own blast-derived pairs table, never replacing it.
// Entirely opt-in via params.synteny_treegrafter_pairs (conf/modules.config
// ext.when), same pattern as params.run_synteny/params.run_structural
// elsewhere in this workflow.
//
// CLASSIFICATION_DIR/XREF_DIR below are hardcoded absolute JuiceFS paths,
// not Nextflow params, matching bin/post_panther.sh's existing convention
// for the same PANTHER12 bulk-data directory (host-local pre-staged data,
// not something every run supplies/stages itself).

process TREEGRAFTER_SYNTENY_PAIRS {
    tag "${ref_meta.id}"
    label 'process_low'

    conda "conda-forge::python=3.9.5"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.9--1' :
        'biocontainers/python:3.9--1' }"

    input:
    path tree_grafter_raw
    path query_fasta
    tuple val(ref_meta), path(ref_genelists), val(ref_prefix)

    output:
    tuple val(ref_meta), path("${ref_meta.id}.treegrafter_pairs.tsv"), emit: pairs

    when:
    task.ext.when == null || task.ext.when

    script:
    def out_tsv = "${ref_meta.id}.treegrafter_pairs.tsv"
    """
    export PATH="${projectDir}/bin:\$PATH"
    treegrafter_synteny_pairs.py \\
        ${tree_grafter_raw} \\
        ${query_fasta} \\
        /mnt/jfs/nextflow/panther12_classifications \\
        /mnt/jfs/nextflow/panther12_ensembl_xref \\
        "${ref_prefix}" \\
        ${ref_genelists} \\
        ${out_tsv}
    """

    stub:
    """
    touch ${ref_meta.id}.treegrafter_pairs.tsv
    """
}

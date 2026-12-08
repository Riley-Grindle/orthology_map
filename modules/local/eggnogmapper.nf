


process EGGNOGMAPPER {
    tag "${ref_meta.id}"
    label "process_high"

    conda "conda-forge::python=3.9.5"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.9--1' :
        'rgrindle/eggnogg-mapper' }"

    input:
    path fasta
    val project_id
    tuple val(ref_meta), path(dmnd)

    output:
    tuple val(ref_meta), path ("*.emapper.seed_orthologs"), emit: egg
    path ("versions.yml")            , emit: versions

    script:
    def args = task.ext.args  ?: ''
    // Per-reference output prefix -- with params.diamond_custom this runs
    // once per configured reference (DIAMOND built each one its own db), so
    // a shared prefix across invocations would collide on publish exactly
    // like the ORTHOFINDER/IADHORE bug fixed alongside this.
    def out_prefix = "${project_id}.${ref_meta.id}"
    if (dmnd instanceof java.util.ArrayList){
        """
        emapper.py \\
            -i $fasta/ \\
            -m diamond \\
            -o $out_prefix \\
            --itype proteins \\
            --cpu \$(nproc) \\
            ${args}

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            eggnog_mapper: \$(emapper.py --version)
        END_VERSIONS
        """
    } else {
        // `-d`/`--database` selects eggnog-mapper's HMMER-mode database, not
        // a custom diamond database -- with `-m diamond` it's silently
        // ignored and emapper.py falls back to its bundled, full
        // cross-species eggnog_proteins.dmnd. `--dmnd_db` is the diamond-mode
        // flag for pointing at this reference-species-only database.
        """
        emapper.py \\
            -i $fasta/ \\
            -m diamond \\
            -o $out_prefix \\
            --itype proteins \\
            --cpu \$(nproc) \\
            --dmnd_db $dmnd \\
            ${args}

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            eggnog_mapper: \$(emapper.py --version)
        END_VERSIONS
        """
    }

    stub:
    """
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        eggnog_mapper: \$(emapper.py --version)
    END_VERSIONS
    """
}





process ORTHOLOGER {

    tag "Logging $project_id"
    label 'process_medium'

    conda "conda-forge::python=3.9.5"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.9--1' :
        'rgrindle/orthologer' }"
    

    input:
    tuple val(meta), path (odbdata)
    tuple val(meta), path (odbwork)
    val path_to_work
    val project_id 

    output:
    tuple val(meta), path ("$odbwork/Cluster/odbproj.og"), emit: loger
    path ("$odbwork/versions.yml")               , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args  ?: ''
    """
    WORKDIR=\$(pwd)

    # ORTHOLOGER derives its internal species labels from the part of each
    # input filename before the first '.', and only allows [a-z0-9_]
    # (case-insensitive). Sanitizing just that leading segment isn't
    # enough -- confirmed via a real run where the query file's extension
    # ("\${params.project_id}.final.transdecoder.pep.fasta" with
    # project_id "ze-mu.08-27-26", so the un-sanitized part after the
    # first dot was "08-27-26.final.transdecoder.pep.fasta") still
    # contained '-' and extra dots. ORTHOLOGER's own import/remap step
    # silently mishandled every single sequence from that file as a
    # result: 25298/25298 zebrafish entries came out of
    # odbproj.og_map tagged "###UNMAPPED", while the mouse reference
    # file (a clean "10090.formatted.fasta", no stray characters
    # anywhere) remapped perfectly (0 unmapped). So sanitize the WHOLE
    # filename here, not just the pre-first-dot label, keeping dots as
    # the only non-alnum/underscore character allowed through (so the
    # first-dot-derived species label is unaffected).
    mkdir -p /odbdata
    for f in $odbdata/*; do
        fname=\$(basename "\$f")
        safe_fname=\$(printf '%s' "\$fname" | tr -c 'A-Za-z0-9_.' '_')
        cp -r "\$f" "/odbdata/\${safe_fname}"
    done
    cd /odbwork
    setup_odb.sh
    orthologer -c import
    cd Sequences/
    capitalize_files.py
    cd ../
    orthologer \\
        -c run \\
        ${args}

    # Copy results back into the Nextflow work directory so outputs are properly staged
    mkdir -p \${WORKDIR}/${odbwork}/Cluster
    cp -r Cluster/. \${WORKDIR}/${odbwork}/Cluster/

    # `orthologer.sh -v` prints a multi-line startup banner rather than a
    # clean version string; pull just the "pipeline version" line so the
    # versions.yml we write stays valid single-line YAML.
    ORTHOLOGER_VERSION=\$(./orthologer.sh -v 2>&1 | grep -m1 'pipeline version' | sed -E 's/^pipeline version[[:space:]]*:[[:space:]]*//' || true)
    ORTHOLOGER_VERSION=\${ORTHOLOGER_VERSION:-unknown}
cat <<-END_VERSIONS > \${WORKDIR}/${odbwork}/versions.yml
"${task.process}":
    orthologer: "\${ORTHOLOGER_VERSION}"
END_VERSIONS
    """

    stub:
    """
cat <<-END_VERSIONS > versions.yml
"${task.process}":
    orthologer: "unknown"
END_VERSIONS
    """

}

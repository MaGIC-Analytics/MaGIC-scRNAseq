process TRANSGENE_APPEND {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/13/1340bf9bd68b2760272dfa0f7d62b3d6703505fd6899fd98407f2225e3917213/data'
        : 'community.wave.seqera.io/library/python:3.14.5--de7566bbce1bfa41'}"

    input:
    tuple val(meta), path(fasta, stageAs: 'input/*'), path(gtf, stageAs: 'input/*')
    path extra_fasta, stageAs: 'extra/*'
    path extra_gtf, stageAs: 'extra/*'

    output:
    tuple val(meta), path("${prefix}.fa")                , emit: fasta
    tuple val(meta), path("${prefix}.gtf")               , emit: gtf
    tuple val(meta), path("${prefix}.added_features.txt"), emit: added
    tuple val(meta), path("${prefix}.notes.txt")         , emit: notes
    path "versions.yml"                                 , emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def extra_fasta_arg = extra_fasta ? "--extra-fasta ${extra_fasta}" : ''
    def extra_gtf_arg   = extra_gtf ? "--extra-gtf ${extra_gtf}" : ''
    """
    sc_reference.py append \\
        --fasta ${fasta} \\
        --gtf ${gtf} \\
        ${extra_fasta_arg} \\
        ${extra_gtf_arg} \\
        --out-fasta ${prefix}.fa \\
        --out-gtf ${prefix}.gtf \\
        --added ${prefix}.added_features.txt \\
        --notes ${prefix}.notes.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.fa
    touch ${prefix}.gtf
    touch ${prefix}.added_features.txt
    touch ${prefix}.notes.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """
}

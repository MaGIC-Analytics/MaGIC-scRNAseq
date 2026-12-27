process POOLED_SUBSAMPLE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/13/1340bf9bd68b2760272dfa0f7d62b3d6703505fd6899fd98407f2225e3917213/data'
        : 'community.wave.seqera.io/library/python:3.14.5--de7566bbce1bfa41'}"

    input:
    tuple val(meta), path(reads, stageAs: 'lanes/?/*')

    output:
    tuple val(meta), path("${prefix}.fastq.gz")      , emit: fastq
    tuple val(meta), path("${prefix}.subsample.json"), emit: counts
    path "versions.yml"                              , emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'pooled_subsample.py'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf '' | gzip -n > ${prefix}.fastq.gz
    echo '{}' > ${prefix}.subsample.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """
}

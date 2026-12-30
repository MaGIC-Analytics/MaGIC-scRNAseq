process AMBIENT_SKIPPED {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/13/1340bf9bd68b2760272dfa0f7d62b3d6703505fd6899fd98407f2225e3917213/data'
        : 'community.wave.seqera.io/library/python:3.14.5--de7566bbce1bfa41'}"

    input:
    tuple val(meta), val(reason)

    output:
    tuple val(meta), path("${prefix}.ambient_summary.json"), emit: summary
    path "versions.yml"                                    , emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    #!/usr/bin/env python3
    import json
    import platform

    summary = {
        "capture_id": "${meta.id}",
        "method": "none",
        "skipped": True,
        "skip_reason": "${reason}",
        "warnings": [],
    }
    with open("${prefix}.ambient_summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)
        print(file=handle)
    with open("versions.yml", "w", encoding="utf-8") as handle:
        print('"${task.process}":', file=handle)
        print(f"    python: {platform.python_version()}", file=handle)
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    cat <<-END_SUMMARY > ${prefix}.ambient_summary.json
    {
      "capture_id": "${meta.id}",
      "method": "none",
      "skipped": true,
      "skip_reason": "${reason}",
      "warnings": []
    }
    END_SUMMARY

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """
}

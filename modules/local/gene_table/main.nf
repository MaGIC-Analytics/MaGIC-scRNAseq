process GENE_TABLE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/13/1340bf9bd68b2760272dfa0f7d62b3d6703505fd6899fd98407f2225e3917213/data'
        : 'community.wave.seqera.io/library/python:3.14.5--de7566bbce1bfa41'}"

    input:
    tuple val(meta), path(gtf, stageAs: 'input/*'), path(added, stageAs: 'input/added/*'), path(star_gene_info, stageAs: 'input/star/*')
    path exogenous_features, stageAs: 'input/listed/*'

    output:
    tuple val(meta), path("genes.tsv")             , emit: genes
    tuple val(meta), path("exogenous_features.txt"), emit: exogenous_features
    tuple val(meta), path("genes_summary.json")    , emit: summary
    tuple val(meta), path("genes_notes.txt")       , emit: notes
    path "versions.yml"                           , emit: versions, topic: versions

    script:
    def args          = task.ext.args ?: ''
    def added_arg     = added ? "--added ${added}" : ''
    def exogenous_arg = exogenous_features ? "--exogenous ${exogenous_features}" : ''
    def star_arg      = star_gene_info ? "--star-gene-info ${star_gene_info}" : ''
    """
    sc_reference.py genes \\
        --gtf ${gtf} \\
        ${added_arg} \\
        ${exogenous_arg} \\
        ${star_arg} \\
        --out genes.tsv \\
        --exogenous-out exogenous_features.txt \\
        --summary genes_summary.json \\
        --notes genes_notes.txt \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """

    stub:
    """
    printf 'gene_id_versioned\\tgene_id\\tgene_symbol\\tgene_type\\tchromosome\\tstart\\tend\\tstrand\\tis_exogenous\\n' > genes.tsv
    touch exogenous_features.txt
    echo '{}' > genes_summary.json
    touch genes_notes.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """
}

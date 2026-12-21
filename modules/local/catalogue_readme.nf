process CATALOGUE_README {
    tag "${catalogue_name}"
    label 'process_single'
    // A copy, not a link: the task must not change the original README
    stageInMode 'copy'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/biopython:1.81':
        'quay.io/biocontainers/biopython:1.81' }"

    input:
    // The output has the same file name as the input, so the input goes in its own folder
    tuple val(meta), path(readme, stageAs: 'input/*')
    val catalogue_name
    val pipeline_version

    output:
    tuple val(meta), path("${readme_name}"), emit: readme
    path "versions.yml"                   , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // "readme.name" includes the staging folder (input/)
    readme_name = readme.toString().tokenize('/').last()
    """
    update_catalogue_readme.py \\
        --readme ${readme} \\
        --catalogue_name ${catalogue_name} \\
        --pipeline_version ${pipeline_version} \\
        --output ${readme_name}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    readme_name = readme.toString().tokenize('/').last()
    """
    touch ${readme_name}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //g')
    END_VERSIONS
    """
}

process KEGG_PANGENOME_COMPLETENESS {
    tag "$meta.id"
    label 'process_single'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/kegg-pathways-completeness:1.4.4--pyhdfd78af_0':
        'biocontainers/kegg-pathways-completeness:1.4.4--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(profile)

    output:
    tuple val(meta), path("${meta.id}_clstr_kegg_comp.tsv"), emit: kegg_comp
    path "versions.yml"                                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Column 6 of the profile is the KEGG KO list of a gene, column 9 the core flag.
    // The KO lists must have no empty entries and the tool must not run on an empty list:
    // kegg-pathways-completeness 1.4.4 counts an empty entry as a KO.
    """
    # core_kos.txt has the KOs of the core genes, pan_kos.txt has the KOs of all the genes
    awk -F'\\t' '!/^#/ && \$9 == "true" {print \$6}' ${profile} \\
        | tr ',' '\\n' | awk '\$0 != "" && \$0 != "-"' | sort -u | paste -sd, - > core_kos.txt
    awk -F'\\t' '!/^#/ {print \$6}' ${profile} \\
        | tr ',' '\\n' | awk '\$0 != "" && \$0 != "-"' | sort -u | paste -sd, - > pan_kos.txt

    # "core" and "pan" are text labels: they select the KO list and name the output table
    tables=""
    for level in core pan; do
        if grep -q . \${level}_kos.txt; then
            give_completeness -l \${level}_kos.txt -r \${level}
            tables="\${tables} --\${level} \${level}_pathways.tsv"
        fi
    done

    keggcomp_DB.py \${tables} --output ${meta.id}_clstr

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kegg-pathways-completeness: \$(give_completeness --version | cut -d' ' -f3)
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_clstr_kegg_comp.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kegg-pathways-completeness: \$(give_completeness --version | cut -d' ' -f3)
    END_VERSIONS
    """
}

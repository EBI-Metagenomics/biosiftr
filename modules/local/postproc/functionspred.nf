process POSTPROC_FUNCTIONSPRED {
    tag "$meta.id"
    label 'process_single'


    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/biopython:1.81':
        'quay.io/biocontainers/biopython:1.81' }"

    input:
    tuple val(meta), path(tax_tsv)
    val(tool)
    val(core_mode)
    path(pangenome_db)
    path(dram_dbs)
    val(run_dram)

    output:
    // One species table and one community table per annotation column of the database.
    // The globs also get the DRAM summaries: the workflow removes them from the community tables.
    tuple val(meta), path("*_species_*.tsv")      , emit: species
    tuple val(meta), path("*_community_*.tsv")    , emit: community
    tuple val(meta), path("*_community_kegg.tsv") , emit: kegg_comm, optional: true
    tuple val(meta), path("*_species_dram_summary.tsv")   , emit: dram_spec, optional: true
    tuple val(meta), path("*_community_dram_summary.tsv") , emit: dram_comm, optional: true
    path "versions.yml"                           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def dram_arg = (run_dram) ? "--dram_out" : ""
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    species2functions.py \\
        --pangenome_db $pangenome_db \\
        --external_db $dram_dbs \\
        --relab $tax_tsv \\
        --core_mode $core_mode \\
        --output ${prefix}_${tool} \\
        ${dram_arg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //g')
        biopython: \$(python -c "import importlib.metadata; print(importlib.metadata.version('biopython'))")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    for table in kegg cazy pfams dram_summary; do
        touch ${prefix}_${tool}_species_\${table}.tsv
        touch ${prefix}_${tool}_community_\${table}.tsv
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //g')
        biopython: \$(python -c "import importlib.metadata; print(importlib.metadata.version('biopython'))")
    END_VERSIONS
    """
}

include { DOWNLOAD_DRAM_DB                      } from "../modules/local/dram/download_dram_db"
include { DOWNLOAD_HUMAN_PHIX_BWAMEM2_INDEX     } from '../modules/local/download_human_phix_bwamem2_index'
include { DOWNLOAD_MGNIFY_GENOMES_REFERENCE_DBS } from "../modules/local/download_mgnify_genomes_reference_dbs"

workflow DOWNLOAD_REFERENCES {
    take:
    biome
    bwamem2_mode
    skip_kegg    // true for a custom database without KEGG annotations: no kegg_completeness_DB


    main:
    dram_dbs = channel.empty()
    biome_sourmash_db = channel.empty()
    biome_genomes_metadata = channel.empty()
    biome_bwa_db = channel.empty()
    biome_pangenome_functional_anns_db = channel.empty()
    biome_kegg_completeness_db = channel.empty()
    human_phix_index = channel.empty()

    dram_dbs_dir = file("${params.reference_dbs}/dram_dbs")

    biome_folder = file("${params.reference_dbs}/${biome}")

    biome_sourmash_db_file = file("${params.reference_dbs}/${biome}/sourmash_species_representatives_k21.sbt.zip")
    biome_genomes_metadata_file = file("${params.reference_dbs}/${biome}/genomes-all_metadata.tsv")
    // The index files can be in the biome folder, in reps_bwamem2/ (output of --new_mgnify_db)
    // or in bwamem2_index/reps_bwamem2/ (output of the download).
    // Only the first folder with index files is used: two copies give a file name collision.
    biome_bwa_db_files = ["", "reps_bwamem2/", "bwamem2_index/reps_bwamem2/"].collect { subdir ->
        file("${params.reference_dbs}/${biome}/${subdir}bwa_reps.*")
    }.find { bwa_files -> bwa_files } ?: []
    biome_pangenome_functional_anns_db_dir = file("${params.reference_dbs}/${biome}/functional_profiles_DB/")
    biome_kegg_completeness_db_dir = file("${params.reference_dbs}/${biome}/kegg_completeness_DB/")

    // DRAM databases
    dram_dbs = dram_dbs_dir.exists()
        ? dram_dbs_dir
        : DOWNLOAD_DRAM_DB().dram_db.first()

    // Human PhiX genome used to decontaminate the reads
    human_phix_index_dir = file("${params.decontamination_indexes}/human_phix*")
    human_phix_index = channel.empty()

    if ( human_phix_index_dir.size() > 0 ) {
        human_phix_index = channel.from( human_phix_index_dir )
    } else {
        human_phix_index = DOWNLOAD_HUMAN_PHIX_BWAMEM2_INDEX().human_phix_index.first()
    }

    // Check if all required files exist for the biome

    def required_dbs = [
        (biome_sourmash_db_file.toString())                : biome_sourmash_db_file.exists(),
        (biome_genomes_metadata_file.toString())           : biome_genomes_metadata_file.exists(),
        (biome_pangenome_functional_anns_db_dir.toString()): biome_pangenome_functional_anns_db_dir.exists(),
    ]
    if ( !skip_kegg ) {
        required_dbs[biome_kegg_completeness_db_dir.toString()] = biome_kegg_completeness_db_dir.exists()
    }
    if ( bwamem2_mode ) {
        required_dbs["${biome_folder}/{,reps_bwamem2/,bwamem2_index/reps_bwamem2/}bwa_reps.*"] = biome_bwa_db_files.size() > 0
    }
    def missing_dbs = required_dbs.findAll { _db_path, found -> !found }.keySet()

    if ( biome_folder.exists() && !missing_dbs ) {
        println "Genomes databases found in ${biome_folder}"
        biome_sourmash_db = biome_sourmash_db_file
        biome_genomes_metadata = biome_genomes_metadata_file
        biome_pangenome_functional_anns_db = biome_pangenome_functional_anns_db_dir
        biome_kegg_completeness_db = skip_kegg ? channel.empty() : biome_kegg_completeness_db_dir
        biome_bwa_db = bwamem2_mode ? biome_bwa_db_files.collect() : channel.empty()
    } else {
        def missing_text = biome_folder.exists() ? missing_dbs.join("\n  ") : biome_folder
        println "Pre-computed genomes databases NOT found. Missing:\n  ${missing_text}\nRunning sbwf to download DBs"
        println "For a custom database without KEGG annotations, use --skip_kegg."
        DOWNLOAD_MGNIFY_GENOMES_REFERENCE_DBS(biome, bwamem2_mode)
        biome_sourmash_db = DOWNLOAD_MGNIFY_GENOMES_REFERENCE_DBS.out.sourmash_db.first()
        biome_genomes_metadata = DOWNLOAD_MGNIFY_GENOMES_REFERENCE_DBS.out.genomes_metadata_tsv.first()
        biome_pangenome_functional_anns_db = DOWNLOAD_MGNIFY_GENOMES_REFERENCE_DBS.out.pangenome_functional_anns_db.first()
        biome_kegg_completeness_db = DOWNLOAD_MGNIFY_GENOMES_REFERENCE_DBS.out.kegg_completeness_db.first()
        biome_bwa_db = bwamem2_mode ? DOWNLOAD_MGNIFY_GENOMES_REFERENCE_DBS.out.bwamem2_index.collect() : channel.empty()
    }

    emit:
    dram_dbs
    biome_sourmash_db
    biome_genomes_metadata
    biome_bwa_db
    biome_pangenome_functional_anns_db
    biome_kegg_completeness_db
    human_phix_index_ch = human_phix_index.collect().map { db_files -> [[id: "human_phix"], db_files] }
}

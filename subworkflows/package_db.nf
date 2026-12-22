/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PACKAGE_DB: indexes and FTP archives of one BioSIFTR database
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Used by the database build workflows (BUILD_MGNIFY_DB, and later BUILD_CUSTOM_DB).
    Input:  the representative genomes, the functional profiles and the KEGG completeness
            tables of the species, and the meta map of the database.
    Output: (publishDir in conf/modules.config, under <outdir>/<catalogue_id>/)
            - sourmash_species_representatives_k21.sbt.zip
            - reps_bwamem2/bwa_reps.fna.*
            - to_upload/{pangenome_functional_profiles,kegg_completeness,reps_bwamem2}.tar.gz
*/

include { SOURMASH_SKETCH as DB_SKETCH      } from '../modules/nf-core/sourmash/sketch/main'
include { SOURMASH_INDEX                    } from '../modules/nf-core/sourmash/index/main'
include { FIND_CONCATENATE as CAT_REPS      } from '../modules/nf-core/find/concatenate/main'
include { BWAMEM2_INDEX                     } from '../modules/nf-core/bwamem2/index/main'
include { TAR as TAR_FUNCTIONS              } from '../modules/nf-core/tar/main'
include { TAR as TAR_KEGG                   } from '../modules/nf-core/tar/main'
include { TAR as TAR_BWAMEM2                } from '../modules/nf-core/tar/main'

workflow PACKAGE_DB {

    take:
    ch_rep_genomes // channel: [ meta, rep.fna ], one per species
    ch_profiles    // channel: [ meta, <rep>_clstr.tsv ], one per species
    ch_kegg_comp   // channel: [ meta, <rep>_clstr_kegg_comp.tsv ], one per species
    db_meta        // map:     [ id: catalogue_id, catalogue: catalogue_id ]

    main:
    ch_versions = channel.empty()

    /*
        Indexes of the representative genomes
    */
    DB_SKETCH(ch_rep_genomes)
    ch_versions = ch_versions.mix(DB_SKETCH.out.versions.first())

    SOURMASH_INDEX(
        DB_SKETCH.out.signatures.map { _meta, signature -> signature }.collect(sort: true).map { signatures -> [db_meta, signatures] },
        21,
    )

    CAT_REPS(
        ch_rep_genomes.map { _meta, genome -> genome }.collect(sort: true).map { genomes -> [db_meta, genomes] }
    )

    BWAMEM2_INDEX(CAT_REPS.out.file_out, 'reps_bwamem2')

    /*
        Archives for the FTP site
    */
    TAR_FUNCTIONS(
        ch_profiles.map { _meta, profile -> profile }.collect(sort: true).map { profiles -> [db_meta + [id: 'pangenome_functional_profiles'], profiles] },
        '.gz',
    )
    TAR_KEGG(
        ch_kegg_comp.map { _meta, table -> table }.collect(sort: true).map { tables -> [db_meta + [id: 'kegg_completeness'], tables] },
        '.gz',
    )
    TAR_BWAMEM2(
        BWAMEM2_INDEX.out.index.map { meta, index -> [meta + [id: 'reps_bwamem2'], index] },
        '.gz',
    )

    emit:
    sourmash_db   = SOURMASH_INDEX.out.signature_index // channel: [ meta, *.sbt.zip ]
    bwamem2_index = BWAMEM2_INDEX.out.index            // channel: [ meta, reps_bwamem2/ ]
    versions      = ch_versions                        // channel: versions.yml (the other tools use the 'versions' topic)
}

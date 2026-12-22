#!/usr/bin/env python3

# Copyright 2025 EMBL - European Bioinformatics Institute
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Make the functional tables of one sample from its species and the pangenome profiles.

Each species of the database has a profile ``<rep>_clstr.tsv`` with 2 header lines::

    #cluster size = <number of genomes>
    #contig  gene_id  start  end  strand  <annotation 1> ... <annotation N>  core

The annotation columns can have any names. MGnify databases have ``kegg``, ``cazy`` and ``pfam``.
A cell has ``-`` (no annotation) or one or more IDs separated by commas.

For each annotation column, the script writes:

- ``<output>_species_<label>.tsv``: presence (1) or absence (0) of each ID in each species.
- ``<output>_community_<label>.tsv``: the number of species that have each ID.

The label is the column name, but ``kegg`` and ``pfam`` keep their old labels ``kegg`` and ``pfams``.
With ``--dram_out``, the script also writes the DRAM summaries. This needs a ``kegg`` column and
gene coordinates.
"""

from __future__ import annotations

import argparse
import gzip
import logging
from pathlib import Path

# The first columns of a profile. The last column is "core".
FIXED_COLUMNS = ["contig", "gene_id", "start", "end", "strand"]

# Old file labels and ID headers of the MGnify columns. Users already read these files.
FILE_LABELS = {"kegg": "kegg", "pfam": "pfams"}
ID_HEADERS = {"kegg": "ko_id", "pfam": "pfam_id"}

NO_ANNOTATION = "-"


def file_label(annotation: str) -> str:
    """Return the label of an annotation column in the output file names.

    :param annotation: The column name.
    :return: The label.
    """
    return FILE_LABELS.get(annotation, annotation)


def id_header(annotation: str) -> str:
    """Return the header of the ID column in the output tables of an annotation.

    :param annotation: The column name.
    :return: The header.
    """
    return ID_HEADERS.get(annotation, annotation + "_id")


def read_header(db_file: Path) -> list[str]:
    """Read the column names of a profile.

    :param db_file: The ``<rep>_clstr.tsv`` file.
    :return: All column names, from ``contig`` to ``core``.
    :raises ValueError: If the columns do not start with the fixed columns and end with ``core``.
    """
    with open(db_file) as input_file:
        next(input_file)
        columns = input_file.readline().rstrip("\n").lstrip("#").split("\t")
    if columns[: len(FIXED_COLUMNS)] != FIXED_COLUMNS or columns[-1] != "core":
        raise ValueError(
            f"{db_file}: the columns must be {' '.join(FIXED_COLUMNS)} <annotations> core, not {' '.join(columns)}"
        )
    return columns


def db_annotations(db_path: Path) -> list[str]:
    """Return the annotation columns of a database.

    All the profiles of a database have the same columns, so the first profile is sufficient.
    The script reads the database, not the detected species, so that a sample without species
    also gets its (empty) tables.

    :param db_path: The folder with the ``*_clstr.tsv`` files.
    :return: The annotation column names, in the order of the file.
    :raises FileNotFoundError: If the folder has no profile.
    """
    profiles = sorted(db_path.glob("*_clstr.tsv"))
    if not profiles:
        raise FileNotFoundError(f"No *_clstr.tsv file in {db_path}")
    return read_header(profiles[0])[len(FIXED_COLUMNS) : -1]


def pfam_parser(pfam_data: Path) -> dict[str, str]:
    """Read the Pfam descriptions.

    :param pfam_data: The ``Pfam-A.hmm.dat.gz`` file.
    :return: The description of each Pfam accession (without version).
    """
    pfam_desc = {}
    with gzip.open(pfam_data, "rt", encoding="utf-8") as input_file:
        entry = []
        for line in input_file:
            line = line.strip()
            if line == "//" and entry:
                entry_dict = {}
                for entry_line in entry:
                    if entry_line.startswith("#=GF DE"):
                        entry_dict["DE"] = entry_line.split("#=GF DE   ")[1]
                    elif entry_line.startswith("#=GF AC"):
                        entry_dict["AC"] = entry_line.split(" ")[-1].split(".")[0]
                if "DE" in entry_dict and "AC" in entry_dict:
                    pfam_desc[entry_dict["AC"]] = entry_dict["DE"]
                entry = []
            else:
                entry.append(line)
    return pfam_desc


def dram_parser(dram_form: Path) -> dict[str, list[str]]:
    """Read the DRAM descriptions of the KEGG and CAZy IDs.

    :param dram_form: The DRAM ``genome_summary_form.tsv`` file.
    :return: The descriptions of each ID.
    """
    dram_desc = {}
    with open(dram_form) as input_file:
        next(input_file)
        for line in input_file:
            l_line = line.rstrip().split("\t")
            gene_id = l_line[0]
            gene_description = l_line[1].replace('"', "")
            descriptions = dram_desc.setdefault(gene_id, [])
            if gene_description not in descriptions:
                descriptions.append(gene_description)
    return dram_desc


def relab_parser(relab_table: Path) -> tuple[list[str], dict[str, str]]:
    """Read the species of a sample.

    :param relab_table: The species relative abundance table (sourmash or bwa-mem2). The first
        column is the lineage of the species, with the representative genome as last element.
    :return: The representative genomes, and the last known rank of each of them.
    """
    taxonomy = {}
    reps_list = []
    with open(relab_table) as input_file:
        next(input_file)
        for line in input_file:
            lineage = line.rstrip().split("\t")[0].split(";")
            rep_genome = lineage.pop(-1)
            reps_list.append(rep_genome)
            # Empty ranks have only the prefix, for example "s__"
            lineage = [element for element in lineage if len(element) != 3]
            taxonomy[rep_genome] = lineage[-1]
    return (reps_list, taxonomy)


def functions_finder(
    reps_list: list[str], db_path: Path, annotations: list[str], core_only: bool
) -> tuple[dict[str, dict[str, set[str]]], dict[str, list[dict[str, str]]], dict[str, str]]:
    """Find the annotation IDs of each species.

    :param reps_list: The representative genomes of the sample.
    :param db_path: The folder with the ``*_clstr.tsv`` files.
    :param annotations: The annotation columns of the database.
    :param core_only: Use only the core genes (``core`` = ``true``).
    :return: The IDs of each annotation in each species (``{annotation: {rep: IDs}}``),
        the genes that are used for each species (one dict per gene, keys are the columns),
        and the position of each gene on its contig.
    :raises ValueError: If a profile does not have the columns of the database.
    """
    species_functions = {annotation: {} for annotation in annotations}
    per_gene_dict = {}
    gene_positions = {}
    columns = FIXED_COLUMNS + annotations + ["core"]
    for rep_genome in reps_list:
        db_file = db_path / (rep_genome + "_clstr.tsv")
        if read_header(db_file) != columns:
            raise ValueError(f"{db_file}: the columns are not the same as in the other profiles")
        for annotation in annotations:
            species_functions[annotation][rep_genome] = set()
        per_gene_dict[rep_genome] = []
        # The positions are counted on all genes, also when only the core genes are used
        positions = {}
        with open(db_file) as input_file:
            next(input_file)
            next(input_file)
            for line in input_file:
                gene = dict(zip(columns, line.rstrip("\n").split("\t")))
                positions[gene["contig"]] = positions.get(gene["contig"], 0) + 1
                gene_positions[gene["gene_id"]] = str(positions[gene["contig"]])
                if core_only and gene["core"] != "true":
                    continue
                per_gene_dict[rep_genome].append(gene)
                for annotation in annotations:
                    if gene[annotation] != NO_ANNOTATION:
                        species_functions[annotation][rep_genome].update(gene[annotation].split(","))
    return (species_functions, per_gene_dict, gene_positions)


def community_writer(species_functions: dict[str, dict[str, set[str]]], output: str) -> None:
    """Write, for each annotation, the number of species that have each ID.

    :param species_functions: The IDs of each annotation in each species.
    :param output: The prefix of the output files. It is also the column name of the counts.
    """
    for annotation, species_ids in species_functions.items():
        counts = {}
        for ids in species_ids.values():
            for function_id in ids:
                counts[function_id] = counts.get(function_id, 0) + 1
        with open(f"{output}_community_{file_label(annotation)}.tsv", "w") as output_file:
            output_file.write(id_header(annotation) + "\t" + output + "\n")
            for function_id in sorted(counts):
                output_file.write(function_id + "\t" + str(counts[function_id]) + "\n")


def species_writer(reps_list: list[str], species_functions: dict[str, dict[str, set[str]]], output: str) -> None:
    """Write, for each annotation, the presence or absence of each ID in each species.

    :param reps_list: The representative genomes of the sample, in the order of the columns.
    :param species_functions: The IDs of each annotation in each species.
    :param output: The prefix of the output files.
    """
    genomes_names = [genome + "_clstr" for genome in reps_list]
    for annotation, species_ids in species_functions.items():
        all_ids = sorted(set().union(*species_ids.values()))
        with open(f"{output}_species_{file_label(annotation)}.tsv", "w") as output_file:
            output_file.write("\t".join([id_header(annotation)] + genomes_names) + "\n")
            for function_id in all_ids:
                presence = ["1" if function_id in species_ids[species] else "0" for species in reps_list]
                output_file.write("\t".join([function_id] + presence) + "\n")


def dram_ready(annotations: list[str], per_gene_dict: dict[str, list[dict[str, str]]]) -> bool:
    """Check that the database can give DRAM summaries.

    DRAM needs KEGG IDs and the gene coordinates. Databases made from custom annotations can have
    no ``kegg`` column, and they have no coordinates (``-``).

    :param annotations: The annotation columns of the database.
    :param per_gene_dict: The genes that are used for each species.
    :return: True if DRAM summaries can be made.
    """
    if "kegg" not in annotations:
        logging.warning("The database has no kegg column: no DRAM summaries")
        return False
    if any(gene["start"] == NO_ANNOTATION for genes in per_gene_dict.values() for gene in genes):
        logging.warning("The database has no gene coordinates: no DRAM summaries")
        return False
    return True


def dram_writer(
    per_gene_dict: dict[str, list[dict[str, str]]],
    gene_positions: dict[str, str],
    taxonomy: dict[str, str],
    pfam_desc: dict[str, str],
    dram_desc: dict[str, list[str]],
    output: str,
) -> None:
    """Write the DRAM summaries of the species and of the community.

    :param per_gene_dict: The genes that are used for each species.
    :param gene_positions: The position of each gene on its contig.
    :param taxonomy: The last known rank of each species.
    :param pfam_desc: The Pfam descriptions.
    :param dram_desc: The DRAM descriptions of the KEGG and CAZy IDs.
    :param output: The prefix of the output files.
    """
    # The first column has the gene_id
    dram_header = [
        "",
        "fasta",
        "scaffold",
        "gene_position",
        "start_position",
        "end_position",
        "strandedness",
        "rank",
        "kegg_id",
        "kegg_hit",
        "pfam_hits",
        "cazy_hits",
        "bin_taxonomy",
    ]

    with open(output + "_species_dram_summary.tsv", "w") as output_sp, open(
        output + "_community_dram_summary.tsv", "w"
    ) as output_comm:
        output_sp.write("\t".join(dram_header) + "\n")

        # Parsing the genes dictionary. We use the species_clstr id instead of fasta
        for species_clstr in per_gene_dict:
            for gene in per_gene_dict[species_clstr]:
                gene_id = gene["gene_id"]
                kegg = gene.get("kegg", NO_ANNOTATION)
                cazy = gene.get("cazy", NO_ANNOTATION)
                pfam = gene.get("pfam", NO_ANNOTATION)
                gene_info = {}

                # Populating handy info
                gene_info["fasta"] = species_clstr + "_clstr: " + taxonomy[species_clstr]
                gene_info["scaffold"] = gene["contig"]
                gene_info["start_position"] = gene["start"]
                gene_info["end_position"] = gene["end"]
                gene_info["strandedness"] = gene["strand"]
                gene_info["bin_taxonomy"] = taxonomy[species_clstr]
                gene_info["gene_position"] = gene_positions[gene_id]

                # Processing cazy, pfam, and kegg descriptions. If no description,
                # then the annotation is discarded to avoid passing depricated annotation to DRAM
                rank = "E"
                if cazy == NO_ANNOTATION:
                    cazy_hits = ""
                else:
                    cazy_desc_list = []
                    for cazy_acc in cazy.split(","):
                        if cazy_acc in dram_desc:
                            for cazy_desc in dram_desc[cazy_acc]:
                                if any([cazy_desc.endswith(";"), cazy_desc.endswith(".")]):
                                    cazy_desc = cazy_desc[:-1]
                                cazy_desc_list.append(cazy_desc)
                            last_element = cazy_desc_list.pop(-1)
                            last_element = last_element + " [" + cazy_acc + "]"
                            cazy_desc_list.append(last_element)

                    if len(cazy_desc_list) > 0:
                        cazy_hits = "; ".join(cazy_desc_list)
                        rank = "D"
                    else:
                        cazy_hits = ""
                gene_info["cazy_hits"] = cazy_hits

                if pfam == NO_ANNOTATION:
                    pfam_hits = ""
                else:
                    pfam_desc_list = set()
                    for pfam_id in pfam.split(","):
                        if pfam_id in pfam_desc:
                            pfam_full_desc = pfam_desc[pfam_id] + " [" + pfam_id + "]"
                            pfam_desc_list.add(pfam_full_desc)
                    if len(pfam_desc_list) > 0:
                        pfam_hits = ";".join(pfam_desc_list)
                        rank = "D"
                    else:
                        pfam_hits = ""
                gene_info["pfam_hits"] = pfam_hits

                if kegg == NO_ANNOTATION:
                    kegg_id = ""
                    kegg_hit = ""
                else:
                    kegg = kegg.replace(",", ";")
                    kegg_id_list, ko_desc_list = set(), set()
                    for ko in kegg.split(";"):
                        if ko in dram_desc:
                            kegg_id_list.add(ko)
                            for ko_desc in dram_desc[ko]:
                                ko_desc_list.add(ko_desc)
                    if len(kegg_id_list) > 0:
                        rank = "C"
                        kegg_id = ";".join(kegg_id_list)
                        kegg_hit = ";".join(ko_desc_list)
                    else:
                        kegg_id = ""
                        kegg_hit = ""
                gene_info["kegg_id"] = kegg_id
                gene_info["kegg_hit"] = kegg_hit
                gene_info["rank"] = rank

                # Writing to output files
                to_print = []
                to_print.append(gene_id)
                for header_key in dram_header[1:]:
                    to_print.append(gene_info[header_key])
                output_sp.write("\t".join(to_print) + "\n")

                gene_info["fasta"] = "community: " + output
                gene_info["bin_taxonomy"] = "community: " + output
                to_print = []
                to_print.append(gene_id)
                for header_key in dram_header[1:]:
                    to_print.append(gene_info[header_key])
                # Genes without annotation (rank E) are left out of the community
                # table: DRAM distill has nothing to count for them, and they make
                # the integrated table too large for DRAM distill memory.
                if rank != "E":
                    output_comm.write("\t".join(to_print) + "\n")
                output_sp.write("\t".join(to_print) + "\n")


def main() -> None:
    """Run the script."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    parser = argparse.ArgumentParser(
        description="This script use the species prediction to generate functional tables from the pangenomic profiles"
    )
    parser.add_argument(
        "--pangenome_db",
        type=Path,
        help="Path to the precomputed database of pangenomic functional profiles",
        required=True,
    )
    parser.add_argument(
        "--external_db",
        type=Path,
        help="Path to the external db where Pfam-A.hmm.dat.gz AND genome_summary_form.tsv files exists",
        required=True,
    )
    parser.add_argument(
        "--relab",
        type=Path,
        help="Species relative abundance table generated from BWA or Sourmash results. The first column is the representative species lineage and the corresponding genome ID",
        required=True,
    )
    parser.add_argument(
        "--core_mode",
        choices=["pan", "core"],
        help="Either `core` or `pan` to indicate the fraction of the pangenome to be used for functional inference. The `core` mode is recommended for large catalogues like human-gut and mouse-gut",
        required=True,
    )
    parser.add_argument(
        "--dram_out",
        action="store_true",
        help="Generate dram summaries for DRAM_distill. Default = false",
    )
    parser.add_argument(
        "--output",
        type=str,
        help="Prefix to be used to name the output files. This string will also be used in headers",
        required=True,
    )
    args = parser.parse_args()

    annotations = db_annotations(args.pangenome_db)
    (reps_list, taxonomy) = relab_parser(args.relab)
    (species_functions, per_gene_dict, gene_positions) = functions_finder(
        reps_list, args.pangenome_db, annotations, args.core_mode == "core"
    )

    community_writer(species_functions, args.output)
    species_writer(reps_list, species_functions, args.output)

    if args.dram_out and dram_ready(annotations, per_gene_dict):
        pfam_desc = pfam_parser(args.external_db / "Pfam-A.hmm.dat.gz")
        dram_desc = dram_parser(args.external_db / "genome_summary_form.tsv")
        dram_writer(per_gene_dict, gene_positions, taxonomy, pfam_desc, dram_desc, args.output)


if __name__ == "__main__":
    main()

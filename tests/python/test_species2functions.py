# Copyright 2026 EMBL - European Bioinformatics Institute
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

"""Tests for bin/species2functions.py."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))

from species2functions import dram_writer  # noqa: E402


def _gene_ids(path: Path) -> list[str]:
    """Return the gene id column of a DRAM summary file, without the header."""
    lines = path.read_text().splitlines()
    return [line.split("\t")[0] for line in lines if not line.startswith("\t")]


def test_dram_writer_community_has_only_annotated_genes(tmp_path: Path) -> None:
    """Genes with no annotation (rank E) are not in the community table."""
    per_gene_dict = {
        "MGYG1": [
            "contig1\tgene_ko\t1\t100\t+\tK00001\t-\t-\tcore",
            "contig1\tgene_pfam\t200\t300\t-\t-\t-\tPF00001\tcore",
            "contig1\tgene_none\t400\t500\t+\t-\t-\t-\tcore",
        ]
    }
    gene_positions = {"gene_ko": "1", "gene_pfam": "2", "gene_none": "3"}
    taxonomy = {"MGYG1": "d__Bacteria;s__Example"}
    pfam_desc = {"PF00001": "Example domain"}
    dram_desc = {"K00001": ["example dehydrogenase"]}
    output = str(tmp_path / "sample")

    dram_writer(per_gene_dict, gene_positions, taxonomy, pfam_desc, dram_desc, output)

    community = _gene_ids(Path(output + "_community_dram_summary.tsv"))
    species = _gene_ids(Path(output + "_species_dram_summary.tsv"))

    assert community == ["gene_ko", "gene_pfam"]
    assert set(species) == {"gene_ko", "gene_pfam", "gene_none"}

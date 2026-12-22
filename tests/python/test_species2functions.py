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

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))

from species2functions import (  # noqa: E402
    community_writer,
    db_annotations,
    dram_ready,
    dram_writer,
    functions_finder,
    species_writer,
)

MGNIFY_HEADER = "#contig\tgene_id\tstart\tend\tstrand\tkegg\tcazy\tpfam\tcore"


def _write_profile(db_path: Path, rep: str, header: str, rows: list[str]) -> None:
    """Write a ``<rep>_clstr.tsv`` profile."""
    lines = [f"#cluster size = {len(rows)}", header] + rows
    (db_path / f"{rep}_clstr.tsv").write_text("\n".join(lines) + "\n")


def _rows(path: Path) -> list[list[str]]:
    """Return the rows of a TSV file, header included."""
    return [line.split("\t") for line in path.read_text().splitlines()]


def _gene_ids(path: Path) -> list[str]:
    """Return the gene id column of a DRAM summary file, without the header."""
    lines = path.read_text().splitlines()
    return [line.split("\t")[0] for line in lines if not line.startswith("\t")]


@pytest.fixture
def mgnify_db(tmp_path: Path) -> Path:
    """A database with the MGnify columns and 2 species."""
    db_path = tmp_path / "db"
    db_path.mkdir()
    _write_profile(
        db_path,
        "MGYG1",
        MGNIFY_HEADER,
        [
            "MGYG1_1\tMGYG1_00001\t1\t100\t1\tK00001,K00002\t-\tPF00001\ttrue",
            "MGYG1_1\tMGYG1_00002\t200\t300\t-1\t-\tGH1\t-\tfalse",
        ],
    )
    _write_profile(
        db_path,
        "MGYG2",
        MGNIFY_HEADER,
        ["MGYG2_1\tMGYG2_00001\t1\t100\t1\tK00001\t-\t-\ttrue"],
    )
    return db_path


def test_mgnify_db_keeps_old_file_names(mgnify_db: Path, tmp_path: Path) -> None:
    """The kegg and pfam tables keep their old names and ID headers; cazy gets a new table."""
    annotations = db_annotations(mgnify_db)
    species_functions, _, _ = functions_finder(["MGYG1", "MGYG2"], mgnify_db, annotations, core_only=False)
    output = str(tmp_path / "sample")

    community_writer(species_functions, output)
    species_writer(["MGYG1", "MGYG2"], species_functions, output)

    assert annotations == ["kegg", "cazy", "pfam"]
    assert _rows(Path(output + "_community_kegg.tsv")) == [
        ["ko_id", output],
        ["K00001", "2"],
        ["K00002", "1"],
    ]
    assert _rows(Path(output + "_species_pfams.tsv")) == [
        ["pfam_id", "MGYG1_clstr", "MGYG2_clstr"],
        ["PF00001", "1", "0"],
    ]
    assert _rows(Path(output + "_species_cazy.tsv")) == [
        ["cazy_id", "MGYG1_clstr", "MGYG2_clstr"],
        ["GH1", "1", "0"],
    ]


def test_core_mode_uses_only_core_genes(mgnify_db: Path) -> None:
    """In core mode, the IDs of the accessory genes are not counted."""
    annotations = db_annotations(mgnify_db)
    species_functions, per_gene_dict, gene_positions = functions_finder(
        ["MGYG1"], mgnify_db, annotations, core_only=True
    )

    assert species_functions["cazy"]["MGYG1"] == set()
    assert [gene["gene_id"] for gene in per_gene_dict["MGYG1"]] == ["MGYG1_00001"]
    # The positions are counted on all genes
    assert gene_positions == {"MGYG1_00001": "1", "MGYG1_00002": "2"}


def test_custom_annotation_columns(tmp_path: Path) -> None:
    """Any annotation column gets its tables, and a sample without species gets empty tables."""
    db_path = tmp_path / "db"
    db_path.mkdir()
    _write_profile(
        db_path,
        "genomeA",
        "#contig\tgene_id\tstart\tend\tstrand\tcog\tcore",
        ["-\tgenomeA_1\t-\t-\t-\tCOG0001\ttrue"],
    )
    annotations = db_annotations(db_path)
    species_functions, _, _ = functions_finder([], db_path, annotations, core_only=False)
    output = str(tmp_path / "empty")

    community_writer(species_functions, output)
    species_writer([], species_functions, output)

    assert annotations == ["cog"]
    assert _rows(Path(output + "_community_cog.tsv")) == [["cog_id", output]]
    assert _rows(Path(output + "_species_cog.tsv")) == [["cog_id"]]


def test_wrong_header_is_an_error(tmp_path: Path) -> None:
    """A profile without the fixed columns and the core column is not accepted."""
    db_path = tmp_path / "db"
    db_path.mkdir()
    _write_profile(db_path, "genomeA", "#gene_id\tkegg", ["genomeA_1\tK00001"])

    with pytest.raises(ValueError, match="the columns must be"):
        db_annotations(db_path)


def test_dram_needs_kegg_and_coordinates() -> None:
    """DRAM summaries need a kegg column and gene coordinates."""
    with_coordinates = {"s1": [{"start": "1"}]}
    without_coordinates = {"s1": [{"start": "-"}]}

    assert dram_ready(["kegg", "pfam"], with_coordinates)
    assert not dram_ready(["pfam"], with_coordinates)
    assert not dram_ready(["kegg"], without_coordinates)


def test_dram_writer_community_has_only_annotated_genes(tmp_path: Path) -> None:
    """Genes with no annotation (rank E) are not in the community table."""
    columns = ["contig", "gene_id", "start", "end", "strand", "kegg", "cazy", "pfam", "core"]
    per_gene_dict = {
        "MGYG1": [
            dict(zip(columns, line.split("\t")))
            for line in [
                "contig1\tgene_ko\t1\t100\t+\tK00001\t-\t-\tcore",
                "contig1\tgene_pfam\t200\t300\t-\t-\t-\tPF00001\tcore",
                "contig1\tgene_none\t400\t500\t+\t-\t-\t-\tcore",
            ]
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

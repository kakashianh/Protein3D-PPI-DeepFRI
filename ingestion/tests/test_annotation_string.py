from __future__ import annotations

import gzip
from pathlib import Path

from annotation_crawler.string import iter_edges, load_alias_map, source_version

ALIASES = """#string_protein_id\talias\tsource
9606.ENSP0001\tP04637\tUniProt_AC
9606.ENSP0001\tTP53\tEnsembl_HGNC
9606.ENSP0002\tP00533\tUniProt_AC
9606.ENSP0003\tP38398\tUniProt_AC
"""

AMBIGUOUS_ALIASES = """#string_protein_id\talias\tsource
9606.ENSP0001\tA6NL51\tUniProt_AC
9606.ENSP0001\tQ00987\tUniProt_AC
9606.ENSP0001\tMDM2\tEnsembl_HGNC
"""

LINKS = """protein1 protein2 combined_score
9606.ENSP0001 9606.ENSP0002 900
9606.ENSP0002 9606.ENSP0001 800
9606.ENSP0001 9606.ENSP0001 999
9606.ENSP0003 9606.ENSP0002 699
9606.ENSP0009 9606.ENSP0002 950
"""


def write_gz(path: Path, text: str) -> Path:
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(text)
    return path


def test_load_alias_map_keeps_only_uniprot_entries(tmp_path: Path) -> None:
    path = write_gz(tmp_path / "aliases.txt.gz", ALIASES)
    mapping = load_alias_map(path)
    assert mapping == {
        "9606.ENSP0001": "P04637",
        "9606.ENSP0002": "P00533",
        "9606.ENSP0003": "P38398",
    }


def test_load_alias_map_prefers_protein_table_accession(tmp_path: Path) -> None:
    path = write_gz(tmp_path / "aliases.txt.gz", AMBIGUOUS_ALIASES)

    without = load_alias_map(path)
    with_proteins = load_alias_map(path, protein_ids={"Q00987"})

    assert without["9606.ENSP0001"] == "A6NL51"
    assert with_proteins["9606.ENSP0001"] == "Q00987"


def test_iter_edges_filters_and_normalises(tmp_path: Path) -> None:
    aliases = load_alias_map(write_gz(tmp_path / "aliases.txt.gz", ALIASES))
    links = write_gz(tmp_path / "9606.protein.links.v12.0.txt.gz", LINKS)

    edges = list(iter_edges(links, aliases, threshold=700))

    pairs = [(edge["protein_a"], edge["protein_b"]) for edge in edges]
    assert pairs == [("P00533", "P04637")]
    assert edges[0]["combined_score"] == 900
    assert all(edge["combined_score"] >= 700 for edge in edges)
    assert all(edge["source"] == "STRING" for edge in edges)
    assert len(edges[0]["download_date"]) == 10
    assert source_version(links) == "v12.0"


def test_iter_edges_can_restrict_to_protein_list(tmp_path: Path) -> None:
    aliases = load_alias_map(write_gz(tmp_path / "aliases.txt.gz", ALIASES))
    links = write_gz(tmp_path / "links.txt.gz", LINKS)

    edges = list(iter_edges(links, aliases, threshold=700, protein_ids={"P04637"}))

    assert edges == []

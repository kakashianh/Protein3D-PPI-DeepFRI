from __future__ import annotations

import gzip
from pathlib import Path

from annotation_crawler.goa import build_annotations, load_obo_terms, parse_gaf, read_gaf_header

GAF = """!gaf-version: 2.2
!date-generated: 2026-12-02 02:31
UniProtKB\tP04637\tP53_HUMAN\tinvolved_in\tGO:0008150\tGO_REF:1\tIEA\t\tP\tp53\tTP53\tprotein\ttaxon:9606\t20260101\tUniProt\t\t
UniProtKB\tP04637\tP53_HUMAN\tNOT|involved_in\tGO:0003674\tGO_REF:2\tEXP\t\tF\tp53\tTP53\tprotein\ttaxon:9606\t20260101\tUniProt\t\t
UniProtKB\tQ99999\tOTHER\tlocated_in\tGO:0005575\tGO_REF:3\tIPI\t\tC\tx\tX\tprotein\ttaxon:9606\t20260101\tUniProt\t\t
UniProtKB\tP04637\tP53_HUMAN\ttoo\tfew\tcolumns
"""

OBO = """format-version: 1.2

[Term]
id: GO:0008150
name: biological_process
namespace: biological_process

[Term]
id: GO:0003674
name: molecular_function
namespace: molecular_function

[Term]
id: GO:0005575
name: cellular_component
namespace: cellular_component
"""


def write_gaf(tmp_path: Path) -> Path:
    path = tmp_path / "goa_human.gaf.gz"
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(GAF)
    return path


def write_obo(tmp_path: Path) -> Path:
    path = tmp_path / "go-basic.obo"
    path.write_text(OBO, encoding="utf-8")
    return path


def test_load_obo_terms(tmp_path: Path) -> None:
    terms = load_obo_terms(write_obo(tmp_path))
    assert terms["GO:0008150"]["name"] == "biological_process"
    assert terms["GO:0005575"]["namespace"] == "CC"


def test_read_header(tmp_path: Path) -> None:
    header = read_gaf_header(write_gaf(tmp_path))
    assert header["date-generated"] == "2026-12-02 02:31"


def test_parse_gaf_maps_namespace_and_negative_flag(tmp_path: Path) -> None:
    gaf = write_gaf(tmp_path)
    terms = load_obo_terms(write_obo(tmp_path))

    rows = list(parse_gaf(gaf, terms=terms, protein_ids={"P04637"}))

    assert len(rows) == 2
    assert rows[0]["namespace"] == "BP"
    assert rows[0]["go_name"] == "biological_process"
    assert rows[0]["is_negative"] is False
    assert rows[1]["namespace"] == "MF"
    assert rows[1]["is_negative"] is True
    assert rows[1]["qualifier"] == "NOT|involved_in"
    assert all(row["source"] == "GOA" for row in rows)


def test_build_annotations_adds_version_and_date(tmp_path: Path) -> None:
    rows = list(build_annotations(write_gaf(tmp_path), write_obo(tmp_path), protein_ids=None))

    assert len(rows) == 3
    assert rows[0]["source_version"] == "2026-12-02 02:31"
    assert len(rows[0]["download_date"]) == 10

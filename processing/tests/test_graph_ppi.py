"""Tests for PPD-14 JanusGraph loader and queries."""

from __future__ import annotations

import socket
import sys
from pathlib import Path
from urllib.parse import urlparse

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from graph import queries  # noqa: E402
from graph.client import open_client, open_traversal, server_url  # noqa: E402
from graph.load_ppi import clean_edges, load_ppi  # noqa: E402


def _server_ready() -> bool:
    parsed = urlparse(server_url())
    try:
        with socket.create_connection((parsed.hostname or "127.0.0.1", parsed.port or 8182), timeout=1):
            return True
    except OSError:
        return False


pytestmark = pytest.mark.skipif(not _server_ready(), reason="JanusGraph Gremlin Server is not running")

PREFIX = "ZZPPD14_"
IDS = [PREFIX + name for name in ("R", "M1", "D", "T1", "T2", "T3")]


def _write_dataset(root: Path) -> dict:
    edges_dir = root / "ppi_edges"
    proteins_dir = root / "proteins"
    mvp_dir = root / "residues"
    for path in (edges_dir, proteins_dir, mvp_dir):
        path.mkdir(parents=True, exist_ok=True)
    r, m1, d, t1, t2, t3 = IDS
    edges = pd.DataFrame(
        [
            (r, m1, 800),
            (r, m1, 810),  # duplicate pair: keep max score
            (d, r, 950),  # reversed pair: normalize to r < d
            (t2, t2, 700),  # self-loop: skip
            (m1, t1, 900),
            (m1, t2, 850),
            (d, t3, 700),
            (t1, t2, 999),
        ],
        columns=["protein_a", "protein_b", "combined_score"],
    )
    edges.to_parquet(edges_dir / "part-0000.parquet", index=False)
    proteins = pd.DataFrame(
        [(uid, "GENE_" + uid.split("_")[-1]) for uid in IDS[:-1]],
        columns=["uniprot_id", "gene_name"],
    )
    proteins.to_parquet(proteins_dir / "part-0000.parquet", index=False)
    pd.DataFrame({"uniprot_id": [r]}).to_parquet(mvp_dir / "part-0000.parquet", index=False)
    return {"edges": edges_dir, "proteins": proteins_dir, "mvp": mvp_dir}


def _drop_ids(ids: list[str]) -> None:
    from gremlin_python.process.traversal import P

    with open_traversal() as g:
        g.V().has("uniprot_id", P.within(*ids)).drop().iterate()


@pytest.fixture(scope="module")
def loaded(tmp_path_factory):
    root = tmp_path_factory.mktemp("ppd14")
    paths = _write_dataset(root)
    _drop_ids(IDS)
    stats = load_ppi(
        edges_path=paths["edges"],
        proteins_path=paths["proteins"],
        mvp_path=paths["mvp"],
        batch_size=3,
        log=lambda *a, **k: None,
    )
    yield {"stats": stats, "paths": paths}
    _drop_ids(IDS)


def test_clean_edges_normalizes_and_skips_bad_rows():
    source = pd.DataFrame(
        [
            ("B", "A", 800),
            ("A", "B", 850),
            ("C", "C", 700),
            ("B", "D", 900),
        ],
        columns=["protein_a", "protein_b", "combined_score"],
    )
    edges, skipped = clean_edges(source)
    assert skipped == {"self_loops": 1, "duplicates": 1}
    assert edges == [("A", "B", 850), ("B", "D", 900)]


def test_load_counts_match_source(loaded):
    stats = loaded["stats"]
    assert stats["source_edges"] == 8
    assert stats["skipped_self_loops"] == 1
    assert stats["skipped_duplicates"] == 1
    assert stats["clean_edges"] == 6
    assert stats["edges_created"] == 6
    assert stats["vertices_created"] == 6
    assert stats["edges_skipped_existing"] == 0


def test_load_twice_is_idempotent(loaded):
    paths = loaded["paths"]
    again = load_ppi(
        edges_path=paths["edges"],
        proteins_path=paths["proteins"],
        mvp_path=paths["mvp"],
        batch_size=4,
        log=lambda *a, **k: None,
    )
    assert again["vertices_created"] == 0
    assert again["edges_created"] == 0
    assert again["edges_skipped_existing"] == 6


def test_neighbors_1_sorted_and_limited(loaded):
    r = IDS[0]
    rows = queries.neighbors_1(r, limit=10)
    assert [row["uniprot_id"] for row in rows] == [IDS[2], IDS[1]]
    assert [row["score"] for row in rows] == [950, 810]
    assert rows[0]["gene_name"] == "GENE_D"
    assert queries.neighbors_1(r, limit=1) == rows[:1]


def test_neighbors_1_missing_protein_is_empty():
    assert queries.neighbors_1("ZZ_NO_SUCH_PROTEIN", limit=5) == []


def test_neighbors_2_excludes_root_and_direct_neighbors(loaded):
    r = IDS[0]
    rows = queries.neighbors_2(r, limit=10)
    by_id = {row["uniprot_id"]: row for row in rows}
    assert set(by_id) == {IDS[3], IDS[4], IDS[5]}
    assert r not in by_id
    assert IDS[1] not in by_id and IDS[2] not in by_id
    assert [row["uniprot_id"] for row in rows] == [IDS[3], IDS[4], IDS[5]]
    assert by_id[IDS[5]]["gene_name"] == ""
    assert queries.neighbors_2("ZZ_NO_SUCH_PROTEIN", limit=5) == []


def test_neighbors_invalid_limit():
    with pytest.raises(ValueError):
        queries.neighbors_1(IDS[0], limit=0)
    with pytest.raises(ValueError):
        queries.neighbors_2(IDS[0], limit=0)


def test_subgraph_two_seeds_induced(loaded):
    r, d = IDS[0], IDS[2]
    seeds_only = queries.subgraph([r, d], hops=0)
    assert {node["uniprot_id"] for node in seeds_only["nodes"]} == {r, d}
    assert seeds_only["edges"] == [
        {"protein_a": min(r, d), "protein_b": max(r, d), "score": 950}
    ]
    result = queries.subgraph([r, d], hops=2)
    node_ids = {node["uniprot_id"] for node in result["nodes"]}
    assert node_ids == set(IDS)
    edge_pairs = {(edge["protein_a"], edge["protein_b"]) for edge in result["edges"]}
    r, m1, d, t1, t2, t3 = IDS
    assert edge_pairs == {
        tuple(sorted((r, m1))),
        tuple(sorted((r, d))),
        tuple(sorted((m1, t1))),
        tuple(sorted((m1, t2))),
        tuple(sorted((d, t3))),
        tuple(sorted((t1, t2))),
    }
    for edge in result["edges"]:
        assert edge["protein_a"] < edge["protein_b"]
    nodes_by_id = {node["uniprot_id"]: node for node in result["nodes"]}
    assert nodes_by_id[r]["in_mvp"] is True
    assert nodes_by_id[IDS[1]]["in_mvp"] is False


def test_subgraph_missing_and_empty():
    assert queries.subgraph(["ZZ_NO_SUCH_PROTEIN"], hops=1) == {"nodes": [], "edges": []}
    assert queries.subgraph([], hops=1) == {"nodes": [], "edges": []}


def _write_simple_dataset(root: Path, ids: list[str], rows: list[tuple]) -> tuple[Path, Path]:
    edges_dir = root / "ppi_edges"
    proteins_dir = root / "proteins"
    edges_dir.mkdir()
    proteins_dir.mkdir()
    pd.DataFrame(rows, columns=["protein_a", "protein_b", "combined_score"]).to_parquet(
        edges_dir / "part-0000.parquet", index=False
    )
    pd.DataFrame([(uid, "") for uid in ids], columns=["uniprot_id", "gene_name"]).to_parquet(
        proteins_dir / "part-0000.parquet", index=False
    )
    return edges_dir, proteins_dir


def test_resume_from_and_limit(tmp_path):
    ids = ["ZZPPD14B_" + name for name in ("A", "B", "C")]
    edges_dir, proteins_dir = _write_simple_dataset(
        tmp_path,
        ids,
        [(ids[0], ids[1], 800), (ids[1], ids[2], 900), (ids[0], ids[2], 700)],
    )
    _drop_ids(ids)
    try:
        # Clean edge order: (A,B), (A,C), (B,C).
        first = load_ppi(
            edges_path=edges_dir,
            proteins_path=proteins_dir,
            mvp_path=None,
            batch_size=10,
            limit=1,
            log=lambda *a, **k: None,
        )
        assert first["edges_created"] == 1
        assert [row["uniprot_id"] for row in queries.neighbors_1(ids[0])] == [ids[1]]
        second = load_ppi(
            edges_path=edges_dir,
            proteins_path=proteins_dir,
            mvp_path=None,
            batch_size=10,
            resume_from=1,
            limit=1,
            log=lambda *a, **k: None,
        )
        assert second["edges_created"] == 1
        assert second["edges_skipped_existing"] == 0
        assert [row["uniprot_id"] for row in queries.neighbors_1(ids[0])] == [ids[1], ids[2]]
        assert [row["uniprot_id"] for row in queries.neighbors_1(ids[1])] == [ids[0]]
        third = load_ppi(
            edges_path=edges_dir,
            proteins_path=proteins_dir,
            mvp_path=None,
            batch_size=10,
            resume_from=2,
            log=lambda *a, **k: None,
        )
        assert third["edges_created"] == 1
        assert [row["uniprot_id"] for row in queries.neighbors_1(ids[1])] == [ids[2], ids[0]]
    finally:
        _drop_ids(ids)


def test_loader_skips_existing_reverse_edge(tmp_path):
    ids = ["ZZPPD14C_A", "ZZPPD14C_B"]
    edges_dir, proteins_dir = _write_simple_dataset(tmp_path, ids, [(ids[0], ids[1], 800)])
    _drop_ids(ids)
    try:
        script = (
            "def va = g.addV('Protein').property('uniprot_id', a).property('gene_name', 'A')"
            ".property('in_mvp', false).next(); "
            "def vb = g.addV('Protein').property('uniprot_id', b).property('gene_name', 'B')"
            ".property('in_mvp', false).next(); "
            "g.V(vb).addE('INTERACTS_WITH')"
            ".to(org.apache.tinkerpop.gremlin.process.traversal.dsl.graph.__.V(va))"
            ".property('score', 777).iterate(); graph.tx().commit(); 1"
        )
        with open_client() as client:
            client.submit(script, {"a": ids[0], "b": ids[1]}).all().result()
        stats = load_ppi(
            edges_path=edges_dir,
            proteins_path=proteins_dir,
            mvp_path=None,
            batch_size=10,
            log=lambda *a, **k: None,
        )
        assert stats["vertices_created"] == 0
        assert stats["edges_created"] == 0
        assert stats["edges_skipped_existing"] == 1
        row = queries.neighbors_1(ids[0])[0]
        assert row["uniprot_id"] == ids[1]
        assert row["score"] == 777
    finally:
        _drop_ids(ids)

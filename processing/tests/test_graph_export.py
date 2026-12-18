"""Tests for PPD-15 graph export to PyTorch Geometric."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import torch

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import graph_build.export as export  # noqa: E402
from graph_build.export import (  # noqa: E402
    build_data,
    check_namespace,
    export_graph,
    load_embeddings,
    load_labels,
    load_splits,
    normalize_score,
    validate_data,
)


def _small_graph():
    nodes = [
        {"uniprot_id": f"P{i}", "gene_name": f"G{i}", "in_mvp": i < 3}
        for i in range(10)
    ]
    edges = [
        {"protein_a": "P0", "protein_b": "P1", "score": 700},
        {"protein_a": "P0", "protein_b": "P1", "score": 900},  # duplicate: keep max
        {"protein_a": "P1", "protein_b": "P2", "score": 999},
        {"protein_a": "P2", "protein_b": "P3", "score": 850},
        {"protein_a": "P1", "protein_b": "P9", "score": 950},  # P9 has no embedding
        {"protein_a": "P4", "protein_b": "P4", "score": 800},  # self-loop
        {"protein_a": "P0", "protein_b": "P4", "score": 750},
        {"protein_a": "P5", "protein_b": "P6", "score": 700},
    ]
    embeddings = {f"P{i}": np.full(4, float(i), dtype=np.float32) for i in range(9)}
    splits = {f"P{i}": ("train" if i < 5 else "val" if i < 7 else "test") for i in range(8)}
    labels = {"P0": {"A"}, "P1": {"A", "B"}, "P8": {"B"}}
    return nodes, edges, embeddings, splits, labels


def test_build_data_small_graph_shapes_and_masks():
    nodes, edges, embeddings, splits, labels = _small_graph()
    data, node_index, stats = build_data(
        nodes, edges, embeddings, splits=splits, labels=labels, terms=["A", "B"]
    )

    # P9 has no embedding -> 9 nodes.
    assert stats["node_count"] == 9
    assert stats["dropped_node_count"] == 1
    assert stats["dropped_nodes"] == ["P9"]
    assert list(node_index["uniprot_id"]) == [f"P{i}" for i in range(9)]
    assert list(node_index["node_idx"]) == list(range(9))
    assert list(node_index["split"]) == ["train"] * 5 + ["val"] * 2 + ["test", ""]
    assert list(node_index["in_mvp"]) == [True, True, True] + [False] * 6

    assert data.x.shape == (9, 4) and data.x.dtype == torch.float32
    assert torch.equal(data.x[0], torch.zeros(4))
    assert torch.equal(data.x[8], torch.full((4,), 8.0))

    # Kept undirected edges: (P0,P1), (P1,P2), (P2,P3), (P0,P4), (P5,P6) = 5.
    assert stats["undirected_edge_count"] == 5
    assert stats["directed_edge_count"] == 10
    assert stats["self_loops_skipped"] == 1
    assert stats["duplicate_edges_merged"] == 1
    assert stats["dropped_edge_count"] == 1
    assert data.edge_index.shape == (2, 10)
    assert data.edge_attr.shape == (10, 1)
    assert data.y.shape == (9, 2)
    assert data.y[0].tolist() == [1.0, 0.0]
    assert data.y[1].tolist() == [1.0, 1.0]
    assert data.y[2].tolist() == [0.0, 0.0]

    # P7 and P8 have no edges; P8 also has no split.
    assert stats["isolated_node_count"] == 2
    assert stats["missing_split_count"] == 1
    assert int(data.train_mask.sum()) == 5
    assert int(data.val_mask.sum()) == 2
    assert int(data.test_mask.sum()) == 1
    assert not bool((data.train_mask & data.val_mask).any())


def test_edges_are_undirected_sorted_and_normalized():
    nodes, edges, embeddings, splits, labels = _small_graph()
    data, _, _ = build_data(nodes, edges, embeddings, splits=splits)
    pairs = list(zip(data.edge_index[0].tolist(), data.edge_index[1].tolist()))
    assert pairs == sorted(pairs)
    assert set(pairs) == {
        (0, 1), (1, 0), (1, 2), (2, 1), (2, 3), (3, 2), (0, 4), (4, 0), (5, 6), (6, 5)
    }
    weights = dict(zip(pairs, data.edge_attr[:, 0].tolist()))
    # Duplicate pair (P0,P1) kept 900 -> (900 - 700) / 299.
    assert weights[(0, 1)] == pytest.approx(200 / 299, abs=1e-6)
    assert weights[(1, 0)] == pytest.approx(200 / 299, abs=1e-6)
    assert weights[(1, 2)] == pytest.approx(1.0)
    assert weights[(5, 6)] == pytest.approx(0.0)


def test_normalize_score_clips_to_range():
    assert normalize_score(700) == 0.0
    assert normalize_score(999) == 1.0
    assert normalize_score(1000) == 1.0
    assert normalize_score(600) == 0.0


def test_reload_with_torch_save_load(tmp_path):
    nodes, edges, embeddings, splits, labels = _small_graph()
    data, node_index, stats = build_data(
        nodes, edges, embeddings, splits=splits, labels=labels, terms=["A", "B"]
    )
    path = tmp_path / "ppi_graph.pt"
    torch.save(data, path)
    loaded = torch.load(path, weights_only=False)
    assert tuple(loaded.x.shape) == (9, 4)
    assert tuple(loaded.edge_index.shape) == (2, 10)
    assert tuple(loaded.edge_attr.shape) == (10, 1)
    assert tuple(loaded.y.shape) == (9, 2)
    assert loaded.train_mask.dtype == torch.bool
    assert loaded.num_nodes == 9
    node_index.to_parquet(tmp_path / "node_index.parquet", index=False)
    frame = pd.read_parquet(tmp_path / "node_index.parquet")
    assert frame.shape == (9, 4)
    validate_data(loaded, stats)


def test_same_input_gives_same_output():
    nodes, edges, embeddings, splits, labels = _small_graph()
    first = build_data(nodes, edges, embeddings, splits, labels, ["A", "B"])
    shuffled_nodes = list(reversed(nodes))
    shuffled_edges = list(reversed(edges))
    reversed_embeddings = dict(reversed(list(embeddings.items())))
    second = build_data(shuffled_nodes, shuffled_edges, reversed_embeddings, splits, labels, ["A", "B"])
    for name in ("x", "edge_index", "edge_attr", "y", "train_mask", "val_mask", "test_mask"):
        assert torch.equal(getattr(first[0], name), getattr(second[0], name))
    assert first[1].equals(second[1])
    assert first[2]["node_count"] == second[2]["node_count"]
    assert first[2]["dropped_nodes"] == second[2]["dropped_nodes"]


def test_no_embedding_raises():
    nodes, edges, embeddings, splits, _ = _small_graph()
    with pytest.raises(ValueError, match="no graph node has an embedding"):
        build_data(nodes, edges, {}, splits=splits)


def test_non_finite_embedding_raises():
    nodes, edges, embeddings, splits, _ = _small_graph()
    embeddings["P1"] = np.array([1.0, np.nan, 0.0, 0.0], dtype=np.float32)
    with pytest.raises(ValueError, match="non-finite"):
        build_data(nodes, edges, embeddings, splits=splits)


def test_wrong_embedding_dim_raises():
    nodes, edges, embeddings, splits, _ = _small_graph()
    embeddings["P1"] = np.ones(3, dtype=np.float32)
    with pytest.raises(ValueError, match="expected 4"):
        build_data(nodes, edges, embeddings, splits=splits)


def test_edge_with_unknown_endpoint_raises():
    nodes, edges, embeddings, splits, _ = _small_graph()
    edges.append({"protein_a": "P0", "protein_b": "UNKNOWN", "score": 800})
    with pytest.raises(ValueError, match="not a node"):
        build_data(nodes, edges, embeddings, splits=splits)


def test_validate_catches_tampered_data():
    nodes, edges, embeddings, splits, labels = _small_graph()
    data, _, stats = build_data(nodes, edges, embeddings, splits=splits)
    data.edge_index[1, 0] = data.edge_index[0, 0]
    with pytest.raises(ValueError, match="self-loop"):
        validate_data(data, stats)

    data, _, stats = build_data(
        nodes, edges, embeddings, splits=splits, labels=labels, terms=["A", "B"]
    )
    data.y[0, 0] = 2.0
    with pytest.raises(ValueError, match="only 0 and 1"):
        validate_data(data, stats)

    data, _, stats = build_data(nodes, edges, embeddings, splits=splits)
    data.val_mask = data.train_mask.clone()
    with pytest.raises(ValueError, match="overlap"):
        validate_data(data, stats)


def test_export_graph_writes_files(tmp_path, monkeypatch):
    nodes, edges, embeddings, splits, labels = _small_graph()
    embeddings_dir = tmp_path / "embeddings" / "model_name=DeepFRI-GCN-MF"
    embeddings_dir.mkdir(parents=True)
    frame = pd.DataFrame(
        {
            "uniprot_id": list(embeddings),
            "embedding": [embeddings[uid].tolist() for uid in embeddings],
            "dataset_version": ["vtest"] * len(embeddings),
            "inference_version": ["inf-test"] * len(embeddings),
        }
    )
    frame.to_parquet(embeddings_dir / "part-0.parquet", index=False)
    splits_path = tmp_path / "splits.parquet"
    pd.DataFrame(
        {"uniprot_id": list(splits), "split": list(splits.values())}
    ).to_parquet(splits_path, index=False)
    labels_path = tmp_path / "labels.parquet"
    rows = [(uid, go_id, "MF", False) for uid, go_ids in labels.items() for go_id in go_ids]
    pd.DataFrame(rows, columns=["uniprot_id", "go_id", "namespace", "is_negative"]).to_parquet(
        labels_path, index=False
    )
    monkeypatch.setattr(export, "subgraph", lambda uids, url=None: {"nodes": nodes, "edges": edges})

    summary = export_graph(
        version="vtest",
        namespace="MF",
        exports_dir=tmp_path / "exports",
        embeddings_path=tmp_path / "embeddings",
        splits_path=splits_path,
        labels_path=labels_path,
    )
    out_dir = tmp_path / "exports" / "vtest"
    assert summary["node_count"] == 9
    assert summary["source_edge_count"] == len(edges)
    assert summary["directed_edge_count"] == 10
    assert summary["term_count"] == 2
    assert (out_dir / "missing_embeddings.txt").read_text(encoding="utf-8") == "P9\n"
    meta = json.loads((out_dir / "meta.json").read_text(encoding="utf-8"))
    assert meta["version"] == "vtest"
    assert meta["namespace"] == "MF"
    assert meta["embedding_info"]["dataset_version"] == ["vtest"]
    assert meta["dropped_node_count"] == 1
    assert meta["dropped_edge_count"] == 1
    assert meta["train_count"] == 5 and meta["val_count"] == 2 and meta["test_count"] == 1
    assert meta["go_terms"] == ["A", "B"]
    assert meta["score_normalization"] == "(score - 700) / (999 - 700), clipped to [0, 1]"
    data = torch.load(out_dir / "ppi_graph.pt", weights_only=False)
    assert data.x.shape == (9, 4)
    assert data.y.shape == (9, 2)
    node_index = pd.read_parquet(out_dir / "node_index.parquet")
    assert list(node_index.columns) == ["uniprot_id", "node_idx", "split", "in_mvp"]
    assert node_index["uniprot_id"].tolist() == [f"P{i}" for i in range(9)]


def test_loaders_read_parquet_inputs(tmp_path):
    embeddings_dir = tmp_path / "embeddings" / "model_name=DeepFRI-GCN-MF"
    embeddings_dir.mkdir(parents=True)
    frame = pd.DataFrame(
        {
            "uniprot_id": ["P1", "P2"],
            "embedding": [[0.1, 0.2], [0.3, 0.4]],
            "dataset_version": ["v1", "v1"],
            "inference_version": ["inf-1", "inf-1"],
        }
    )
    frame.to_parquet(embeddings_dir / "part-0.parquet", index=False)
    embeddings, info = load_embeddings(tmp_path / "embeddings", "mf")
    assert sorted(embeddings) == ["P1", "P2"]
    assert embeddings["P1"].dtype == np.float32
    assert info["dataset_version"] == ["v1"]
    with pytest.raises(ValueError, match="no embedding"):
        load_embeddings(tmp_path / "embeddings", "BP")

    splits_path = tmp_path / "splits.parquet"
    pd.DataFrame({"uniprot_id": ["P1", "P2"], "split": ["train", "test"]}).to_parquet(
        splits_path, index=False
    )
    assert load_splits(splits_path) == {"P1": "train", "P2": "test"}
    bad = tmp_path / "bad_splits.parquet"
    pd.DataFrame({"uniprot_id": ["P1", "P1"], "split": ["train", "val"]}).to_parquet(
        bad, index=False
    )
    with pytest.raises(ValueError, match="more than one split"):
        load_splits(bad)

    labels_path = tmp_path / "labels.parquet"
    pd.DataFrame(
        {
            "uniprot_id": ["P1", "P1", "P2"],
            "go_id": ["GO:1", "GO:2", "GO:1"],
            "namespace": ["MF", "MF", "MF"],
            "is_negative": [False, True, False],
        }
    ).to_parquet(labels_path, index=False)
    labels, terms = load_labels(labels_path, "MF")
    assert terms == ["GO:1"]
    assert labels["P1"] == {"GO:1"}
    assert labels["P2"] == {"GO:1"}


def test_check_namespace():
    assert check_namespace("cc") == "CC"
    with pytest.raises(ValueError, match="unknown namespace"):
        check_namespace("XX")

"""Tests for PPD-16 GraphSAGE/GAT training and predictions (synthetic graph)."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import torch
from torch_geometric.data import Data

from gnn.compare import compare_models
from gnn.data import prepare_dataset, validate_export
from gnn.model import build_model, load_checkpoint, predict_scores, save_checkpoint
from gnn.predict import predict_namespace
from gnn.train import TrainConfig, train_namespace, train_one

TERMS = ["GO:0000001", "GO:0000002", "GO:0000003", "GO:0000004"]


def _synthetic_data(seed: int = 0, n_nodes: int = 20) -> Data:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=(n_nodes, 8)).astype(np.float32)
    # Edges only among nodes 0..13, so nodes 14..19 are isolated.
    pairs = [(i, i + 1) for i in range(13)] + [(0, 5), (2, 7), (4, 9), (6, 11), (8, 13)]
    directed = []
    for a, b in sorted(set(pairs)):
        directed.extend([(a, b), (b, a)])
    directed.sort()
    edge_index = torch.tensor(
        [[a for a, _ in directed], [b for _, b in directed]], dtype=torch.int64
    )
    y = (x[:, :4] > 0).astype(np.float32)
    train_mask = torch.zeros(n_nodes, dtype=torch.bool)
    val_mask = torch.zeros(n_nodes, dtype=torch.bool)
    test_mask = torch.zeros(n_nodes, dtype=torch.bool)
    train_mask[:12] = True
    val_mask[12:16] = True
    test_mask[16:] = True
    return Data(
        x=torch.from_numpy(x),
        edge_index=edge_index,
        edge_attr=torch.ones((len(directed), 1), dtype=torch.float32),
        y=torch.from_numpy(y),
        train_mask=train_mask,
        val_mask=val_mask,
        test_mask=test_mask,
        num_nodes=n_nodes,
    )


def _dataset(seed: int = 0, min_positives: int = 1):
    data = _synthetic_data(seed)
    return prepare_dataset(data, TERMS, "MF", min_positives=min_positives)


@pytest.mark.parametrize("model_name,heads", [("graphsage", 4), ("gat", 2)])
def test_forward_shapes_and_isolated_nodes(model_name, heads):
    data = _synthetic_data()
    model = build_model(model_name, 8, 16, len(TERMS), dropout=0.0, heads=heads)
    scores = predict_scores(model, data.x, data.edge_index)
    assert scores.shape == (20, len(TERMS))
    assert np.isfinite(scores).all()
    assert scores.min() >= 0.0 and scores.max() <= 1.0


def test_forward_with_no_edges():
    data = _synthetic_data()
    model = build_model("graphsage", 8, 16, len(TERMS), dropout=0.0)
    scores = predict_scores(model, data.x, torch.empty((2, 0), dtype=torch.int64))
    assert scores.shape == (20, len(TERMS))


@pytest.mark.parametrize("model_name,heads", [("graphsage", 4), ("gat", 2)])
def test_train_loss_decreases(model_name, heads):
    dataset = _dataset()
    config = TrainConfig(
        hidden=16,
        dropout=0.0,
        lr=5e-3,
        epochs=120,
        patience=120,
        heads=heads,
        weight_decay=0.0,
    )
    run = train_one(dataset, model_name, config, seed=0)
    losses = [row["train_loss"] for row in run["history"]]
    assert losses[-1] < losses[0]
    assert np.isfinite(run["val_fmax"])
    assert run["best_epoch"] >= 1


def test_unknown_model_raises():
    with pytest.raises(ValueError, match="unknown model"):
        build_model("gcn", 8, 16, 4, 0.0)
    with pytest.raises(ValueError, match="divisible"):
        build_model("gat", 8, 15, 4, 0.0, heads=4)


def test_train_config_validation():
    with pytest.raises(ValueError, match="epochs"):
        TrainConfig(epochs=0)
    with pytest.raises(ValueError, match="patience"):
        TrainConfig(patience=0)
    with pytest.raises(ValueError, match="dropout"):
        TrainConfig(dropout=1.0)
    with pytest.raises(ValueError, match="lr"):
        TrainConfig(lr=0.0)


def test_checkpoint_reload_gives_same_scores(tmp_path):
    dataset = _dataset()
    config = TrainConfig(hidden=16, dropout=0.0, epochs=10, patience=10, heads=2)
    run = train_one(dataset, "gat", config, seed=0)
    meta = {
        "model": "gat",
        "model_version": "gnn-gat-0.1",
        "dim": 8,
        "hidden": 16,
        "dropout": 0.0,
        "heads": 2,
        "terms": dataset.terms,
        "namespace": "MF",
    }
    path = tmp_path / "checkpoint.pt"
    save_checkpoint(path, run["model"], meta)
    loaded, loaded_meta = load_checkpoint(path)
    assert loaded_meta["model"] == "gat"
    scores = predict_scores(run["model"], dataset.x, dataset.edge_index)
    reloaded = predict_scores(loaded, dataset.x, dataset.edge_index)
    assert np.allclose(scores, reloaded, atol=1e-7)


def test_test_labels_do_not_affect_training():
    dataset = _dataset()
    changed_data = _synthetic_data()
    changed_data.y[changed_data.test_mask] = 1.0 - changed_data.y[changed_data.test_mask]
    changed = prepare_dataset(changed_data, TERMS, "MF", min_positives=1)
    config = TrainConfig(hidden=16, dropout=0.1, epochs=15, patience=15)
    first = train_one(dataset, "graphsage", config, seed=0)
    second = train_one(changed, "graphsage", config, seed=0)
    assert first["history"] == second["history"]
    assert first["val_fmax"] == second["val_fmax"]
    scores_first = predict_scores(first["model"], dataset.x, dataset.edge_index)
    scores_second = predict_scores(second["model"], changed.x, changed.edge_index)
    assert np.allclose(scores_first, scores_second, atol=1e-7)


def test_prepare_dataset_filters_terms():
    data = _synthetic_data()
    data.y[:, 3] = 0.0
    dataset = prepare_dataset(data, TERMS, "MF", min_positives=1)
    assert len(dataset.terms) == 3
    assert "GO:0000004" not in dataset.terms
    with pytest.raises(ValueError, match="no GO term"):
        prepare_dataset(data, TERMS, "MF", min_positives=100)


def _write_export(tmp_path: Path, data: Data) -> Path:
    root = tmp_path / "exports" / "vtest-MF"
    root.mkdir(parents=True)
    torch.save(data, root / "ppi_graph.pt")
    meta = {
        "version": "vtest-MF",
        "namespace": "MF",
        "go_terms": TERMS,
        "embedding_dim": int(data.x.shape[1]),
    }
    (root / "meta.json").write_text(json.dumps(meta), encoding="utf-8")
    splits = []
    for index in range(data.num_nodes):
        if bool(data.train_mask[index]):
            splits.append("train")
        elif bool(data.val_mask[index]):
            splits.append("val")
        elif bool(data.test_mask[index]):
            splits.append("test")
        else:
            splits.append("")
    node_index = pd.DataFrame(
        {
            "uniprot_id": [f"P{index:02d}" for index in range(data.num_nodes)],
            "node_idx": list(range(data.num_nodes)),
            "split": splits,
            "in_mvp": [False] * data.num_nodes,
        }
    )
    node_index.to_parquet(root / "node_index.parquet", index=False)
    return tmp_path / "exports"


def test_validate_export_catches_mask_mismatch(tmp_path):
    data = _synthetic_data()
    graph_root = _write_export(tmp_path, data)
    directory = graph_root / "vtest-MF"
    meta = json.loads((directory / "meta.json").read_text(encoding="utf-8"))
    node_index = pd.read_parquet(directory / "node_index.parquet")
    validate_export(data, meta, node_index)
    node_index.loc[0, "split"] = "test"
    with pytest.raises(ValueError, match="does not match node_index"):
        validate_export(data, meta, node_index)

    fresh = pd.read_parquet(directory / "node_index.parquet")
    bad_y = _synthetic_data()
    bad_y.y[0, 0] = 2.0
    with pytest.raises(ValueError, match="only 0 and 1"):
        validate_export(bad_y, meta, fresh)
    loop = _synthetic_data()
    loop.edge_index[1, 0] = loop.edge_index[0, 0]
    with pytest.raises(ValueError, match="self-loop"):
        validate_export(loop, meta, fresh)
    duplicate = _synthetic_data()
    dup_index = fresh.copy()
    dup_index.loc[1, "uniprot_id"] = dup_index.loc[0, "uniprot_id"]
    with pytest.raises(ValueError, match="duplicate uniprot_id"):
        validate_export(duplicate, meta, dup_index)


def test_predict_namespace_writes_evaluation_format(tmp_path):
    data = _synthetic_data()
    graph_root = _write_export(tmp_path, data)
    dataset = prepare_dataset(data, TERMS, "MF", min_positives=1)
    config = TrainConfig(hidden=16, dropout=0.0, epochs=10, patience=10)
    summary = train_namespace(
        dataset,
        "graphsage",
        config,
        [0],
        models_dir=tmp_path / "models",
        logs_dir=tmp_path / "logs",
        min_positives=1,
    )
    assert summary["n_terms"] == len(dataset.terms)
    assert (tmp_path / "models" / "graphsage" / "MF" / "checkpoint.pt").is_file()
    metrics = json.loads(
        (tmp_path / "models" / "graphsage" / "MF" / "metrics.json").read_text(encoding="utf-8")
    )
    assert metrics["seeds"][0]["seed"] == 0
    assert "test_fmax_mean" in metrics

    result = predict_namespace(
        "graphsage",
        "MF",
        graph_root,
        "vtest",
        models_dir=tmp_path / "models",
        predictions_dir=tmp_path / "preds",
    )
    assert result["rows"] == data.num_nodes * len(dataset.terms)
    frame = pd.read_parquet(tmp_path / "preds" / "graphsage" / "MF" / "predictions.parquet")
    assert list(frame.columns) == ["uniprot_id", "go_id", "score", "namespace", "split", "model_version"]
    assert not frame.duplicated(["uniprot_id", "go_id"]).any()
    assert frame["uniprot_id"].nunique() == data.num_nodes
    assert set(frame["go_id"]) == set(dataset.terms)
    assert frame["score"].between(0, 1).all()
    assert set(frame["split"]) == {"train", "val", "test"}
    saved_model, _ = load_checkpoint(tmp_path / "models" / "graphsage" / "MF" / "checkpoint.pt")
    raw = predict_scores(saved_model, data.x, data.edge_index)
    assert np.allclose(frame["score"].to_numpy(), raw.reshape(-1), atol=1e-6)


def test_compare_models_with_ppd18(tmp_path):
    graph_root = tmp_path / "exports"
    root = graph_root / "vtest-MF"
    root.mkdir(parents=True)
    (root / "ppi_graph.pt").write_bytes(b"")
    node_index = pd.DataFrame(
        {
            "uniprot_id": ["P0", "P1", "P2", "P3"],
            "node_idx": [0, 1, 2, 3],
            "split": ["train", "val", "test", "test"],
            "in_mvp": [False] * 4,
        }
    )
    node_index.to_parquet(root / "node_index.parquet", index=False)
    labels = tmp_path / "labels.parquet"
    pd.DataFrame(
        {
            "uniprot_id": ["P2", "P3"],
            "go_id": ["GO:1", "GO:2"],
            "namespace": ["MF", "MF"],
            "is_negative": [False, False],
        }
    ).to_parquet(labels, index=False)
    rows = []
    for uid in ["P0", "P1", "P2", "P3"]:
        for go_id, score in [("GO:1", 0.8), ("GO:2", 0.2)]:
            rows.append(
                {
                    "uniprot_id": uid,
                    "go_id": go_id,
                    "score": score,
                    "namespace": "MF",
                    "split": "test",
                    "model_version": "test-model-0.1",
                }
            )
    predictions = pd.DataFrame(rows)
    for path in (
        tmp_path / "baseline" / "MF" / "predictions.parquet",
        tmp_path / "preds" / "graphsage" / "MF" / "predictions.parquet",
    ):
        path.parent.mkdir(parents=True, exist_ok=True)
        predictions.to_parquet(path, index=False)

    out_csv = tmp_path / "comparison.csv"
    out_md = tmp_path / "comparison.md"
    results = compare_models(
        graph_root,
        "vtest",
        baseline_predictions=tmp_path / "baseline",
        predictions_dir=tmp_path / "preds",
        labels_path=labels,
        models=("graphsage",),
        namespaces=("MF",),
        splits=("test",),
        out_csv=out_csv,
        out_md=out_md,
    )
    assert len(results) == 2
    assert {row["model"] for row in results} == {"test-model-0.1"}
    assert all(row["n_proteins"] == 2 for row in results)
    assert out_csv.is_file() and out_md.is_file()

"""Tests for PPD-19 ablation: features, data alignment, runners and report."""

from __future__ import annotations

import sys
import types
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import torch

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.ablation import features  # noqa: E402
from experiments.ablation.data import (  # noqa: E402
    build_mlp_dataset,
    common_proteins,
    common_split_map,
    label_sets,
    pad_predictions,
    prediction_frame,
    predictions_path,
    save_predictions,
    select_terms,
    validate_alignment,
)
from experiments.ablation.report import (  # noqa: E402
    SUMMARY_COLUMNS,
    ablation_table_markdown,
    build_report,
    contribution_markdown,
    contribution_values,
    select_best_config,
    summarize,
)
from experiments.ablation.runners import compare_predictions, run_mlp_config  # noqa: E402
from go_head.predict import PREDICTION_COLUMNS  # noqa: E402


def _edge_index() -> torch.Tensor:
    pairs = [(0, 1), (1, 2), (0, 2), (2, 3), (0, 3)]
    directed = []
    for left, right in pairs:
        directed.extend([(left, right), (right, left)])
    directed.sort()
    return torch.tensor(
        [[left for left, _ in directed], [right for _, right in directed]], dtype=torch.int64
    )


class _FakeTokenizer:
    cls_token_id = 0
    eos_token_id = 2
    pad_token_id = 1
    model_max_length = 6

    @classmethod
    def from_pretrained(cls, name):
        return cls()

    def __call__(self, texts, return_tensors=None, padding=None):
        ids = [[0] + [3 + (ord(char) % 5) for char in text] + [2] for text in texts]
        length = max(len(row) for row in ids)
        padded = [row + [1] * (length - len(row)) for row in ids]
        mask = [[1] * len(row) + [0] * (length - len(row)) for row in ids]
        return {"input_ids": torch.tensor(padded), "attention_mask": torch.tensor(mask)}


class _FakeModel:
    config = types.SimpleNamespace(max_position_embeddings=6)

    @classmethod
    def from_pretrained(cls, name):
        return cls()

    def eval(self):
        return self

    def __call__(self, input_ids, attention_mask):
        tokens = input_ids.float()
        position = torch.arange(input_ids.shape[1], dtype=torch.float32).view(1, -1)
        hidden = torch.stack([tokens + 0.1 * position, torch.ones_like(tokens)], dim=-1)
        return types.SimpleNamespace(last_hidden_state=hidden)


def test_mean_pool_residues_ignores_special_and_pad_tokens():
    hidden = torch.tensor([[[1.0, 10.0], [3.0, 30.0], [5.0, 50.0], [7.0, 70.0], [9.0, 90.0]]])
    input_ids = torch.tensor([[0, 4, 5, 2, 1]])
    attention_mask = torch.tensor([[1, 1, 1, 1, 0]])
    pooled = features.mean_pool_residues(hidden, input_ids, attention_mask, [0, 1, 2])
    assert pooled.shape == (1, 2)
    assert torch.allclose(pooled[0], torch.tensor([4.0, 40.0]))


def test_compute_esm2_embeddings_chunks_and_weights(tmp_path, monkeypatch):
    fake = types.ModuleType("transformers")
    fake.__version__ = "test"
    fake.AutoTokenizer = _FakeTokenizer
    fake.AutoModel = _FakeModel
    monkeypatch.setitem(sys.modules, "transformers", fake)

    sequences = pd.DataFrame({"uniprot_id": ["P2", "P1"], "sequence": ["ACDEFGH", "MKL"]})
    output = tmp_path / "esm2" / "embeddings.parquet"
    summary = features.compute_esm2_embeddings(sequences, output, model_name="fake", batch_size=1)
    assert summary["dim"] == 2
    assert summary["max_residues_per_chunk"] == 4
    assert summary["n_chunks"] == 3
    assert (tmp_path / "esm2" / "meta.json").is_file()

    ids, matrix = features.load_embedding_table(output)
    assert ids == ["P1", "P2"]
    tokenizer = _FakeTokenizer()
    model = _FakeModel()

    def expected(sequence: str) -> np.ndarray:
        total = np.zeros(2)
        weight = 0
        for start in range(0, len(sequence), 4):
            piece = sequence[start : start + 4]
            encoded = tokenizer([piece], return_tensors="pt")
            with torch.no_grad():
                hidden = model(**encoded).last_hidden_state
            pooled = features.mean_pool_residues(
                hidden, encoded["input_ids"], encoded["attention_mask"], [0, 1, 2]
            ).numpy()[0]
            total += pooled * len(piece)
            weight += len(piece)
        return total / weight

    np.testing.assert_allclose(matrix[0], expected("MKL"), rtol=1e-6, atol=1e-6)
    np.testing.assert_allclose(matrix[1], expected("ACDEFGH"), rtol=1e-6, atol=1e-6)

    with pytest.raises(ValueError, match="duplicate"):
        features.compute_esm2_embeddings(
            pd.DataFrame({"uniprot_id": ["P1", "P1"], "sequence": ["AC", "AC"]}), output
        )


def test_random_walks_and_node2vec_zero_for_isolated_nodes():
    edge_index = _edge_index()
    walks = features.random_walks(edge_index, 8, walk_length=6, walks_per_node=3, seed=1)
    assert len(walks) == 4 * 3
    assert all(len(walk) == 6 for walk in walks)
    assert {node for walk in walks for node in walk} <= {0, 1, 2, 3}
    assert walks == features.random_walks(edge_index, 8, walk_length=6, walks_per_node=3, seed=1)
    assert walks != features.random_walks(edge_index, 8, walk_length=6, walks_per_node=3, seed=2)

    matrix = features.train_node2vec(
        walks, 8, dim=8, window=2, negatives=2, epochs=2, lr=0.05, batch_size=16, seed=0
    )
    assert matrix.shape == (8, 8)
    assert np.isfinite(matrix).all()
    assert np.all(matrix[4:] == 0)
    assert np.any(matrix[:4] != 0)
    again = features.train_node2vec(
        walks, 8, dim=8, window=2, negatives=2, epochs=2, lr=0.05, batch_size=16, seed=0
    )
    np.testing.assert_allclose(matrix, again)

    empty = features.train_node2vec(
        [], 4, dim=4, window=2, negatives=1, epochs=1, lr=0.01, batch_size=4
    )
    assert np.all(empty == 0)

    with pytest.raises(ValueError, match="walk_length"):
        features.random_walks(edge_index, 8, walk_length=0, walks_per_node=1)
    with pytest.raises(ValueError, match="negatives"):
        features.train_node2vec(
            walks, 8, dim=4, window=2, negatives=0, epochs=1, lr=0.01, batch_size=4
        )


def test_select_terms_and_build_mlp_dataset():
    rows = []
    for uniprot_id in ("P0", "P1", "P2", "P3"):
        rows.append((uniprot_id, "GO:1", "MF"))
    rows += [("P0", "GO:2", "MF"), ("P1", "GO:2", "MF"), ("P4", "GO:2", "MF")]
    rows += [("P0", "GO:3", "MF"), ("P1", "GO:3", "MF"), ("P2", "GO:3", "MF")]
    rows += [("P5", "GO:1", "MF")]
    frame = pd.DataFrame(rows, columns=["uniprot_id", "go_id", "namespace"])
    split_by_id = {
        "P0": "train",
        "P1": "train",
        "P2": "train",
        "P3": "train",
        "P4": "val",
        "P5": "test",
    }
    train_ids = [key for key, value in split_by_id.items() if value == "train"]
    terms = select_terms(frame, train_ids, min_positives=3)
    assert terms == ["GO:1", "GO:3"]
    labels = label_sets(frame)
    assert labels["P4"] == {"GO:2"}

    ids = ["P0", "P1", "P2", "P3", "P4", "P5"]
    matrix = np.arange(12, dtype=np.float32).reshape(6, 2)
    dataset = build_mlp_dataset(ids, matrix, split_by_id, labels, terms, "MF", min_positives=3)
    assert dataset.uniprot_ids == ["P0", "P1", "P2", "P3", "P4"]
    assert list(dataset.splits) == ["train", "train", "train", "train", "val"]
    assert dataset.y.shape == (5, 2)
    assert dataset.y[:, 0].sum() == 4
    assert dataset.y[:, 1].sum() == 3

    with pytest.raises(ValueError, match="min_positives"):
        select_terms(frame, train_ids, min_positives=0)
    with pytest.raises(ValueError, match="no GO term"):
        select_terms(frame, train_ids, min_positives=10)
    with pytest.raises(ValueError, match="duplicate"):
        build_mlp_dataset(["P0", "P0"], matrix[:2], split_by_id, labels, terms, "MF")
    with pytest.raises(ValueError, match="no train/val protein"):
        build_mlp_dataset(["P5"], matrix[:1], split_by_id, labels, terms, "MF")


def test_prediction_frame_pad_and_alignment():
    split_by_id = {"P0": "train", "P1": "val", "P2": "test"}
    scores = np.array([[0.2, 0.8], [0.1, 0.9], [0.3, 0.7]], dtype=np.float32)
    frame = prediction_frame(
        ["P0", "P1", "P2"], ["GO:1", "GO:2"], scores, "MF", split_by_id, "model-x"
    )
    assert list(frame.columns) == PREDICTION_COLUMNS
    assert len(frame) == 6
    assert frame["split"].tolist() == ["train", "train", "val", "val", "test", "test"]

    with pytest.raises(ValueError, match="leave \\[0, 1\\]"):
        prediction_frame(["P0"], ["GO:1"], np.array([[1.2]]), "MF", split_by_id, "m")
    with pytest.raises(ValueError, match="duplicate"):
        prediction_frame(["P0"], ["GO:1", "GO:1"], np.array([[0.1, 0.2]]), "MF", split_by_id, "m")
    with pytest.raises(ValueError, match="missing from splits"):
        prediction_frame(["PX"], ["GO:1"], np.array([[0.1]]), "MF", split_by_id, "m")

    partial = frame[frame["go_id"] == "GO:1"].copy()
    padded = pad_predictions(partial, ["GO:1", "GO:2"])
    assert len(padded) == 6
    assert padded.loc[padded["go_id"] == "GO:2", "score"].eq(0.0).all()
    assert padded["split"].tolist() == ["train", "train", "val", "val", "test", "test"]
    with pytest.raises(ValueError, match="outside the fixed set"):
        pad_predictions(frame, ["GO:1"])
    with pytest.raises(ValueError, match="duplicate"):
        pad_predictions(pd.concat([frame, frame.iloc[:1]]), ["GO:1", "GO:2"])

    label_frame = pd.DataFrame(
        {"uniprot_id": ["P0", "P1", "P2"], "go_id": ["GO:1", "GO:2", "GO:1"]}
    )
    split_map = {"P0": "train", "P1": "val", "P2": "test"}
    summary = validate_alignment(
        {"A": padded, "B": padded}, split_map, ["GO:1", "GO:2"], label_frame, "MF"
    )
    assert summary["n_proteins"] == 3 and summary["n_test"] == 1
    broken = padded[padded["uniprot_id"] != "P2"]
    with pytest.raises(ValueError, match="protein set"):
        validate_alignment({"A": broken}, split_map, ["GO:1", "GO:2"], label_frame, "MF")
    wrong_split = padded.copy()
    wrong_split.loc[wrong_split["uniprot_id"] == "P2", "split"] = "val"
    with pytest.raises(ValueError, match="protein set differs"):
        validate_alignment({"A": wrong_split}, split_map, ["GO:1", "GO:2"], label_frame, "MF")
    with pytest.raises(ValueError, match="fixed term set misses"):
        validate_alignment(
            {"A": padded},
            split_map,
            ["GO:1"],
            label_frame,
            "MF",
        )
    assert common_proteins(split_map, [{"P0", "P1", "P2"}, {"P1", "P2"}]) == ["P1", "P2"]
    assert common_split_map(split_map, ["P0", "P1", "P2"]) == split_map


def test_compare_predictions():
    split_by_id = {"P0": "train"}
    left = prediction_frame(["P0"], ["GO:1"], np.array([[0.2]]), "MF", split_by_id, "m")
    right = prediction_frame(["P0"], ["GO:1"], np.array([[0.25]]), "MF", split_by_id, "m")
    assert compare_predictions(left, right) == pytest.approx(0.05, abs=1e-6)
    other = prediction_frame(["P0"], ["GO:2"], np.array([[0.2]]), "MF", split_by_id, "m")
    with pytest.raises(ValueError, match="keys differ"):
        compare_predictions(left, other)


def test_run_mlp_config_writes_predictions_and_is_reproducible(tmp_path):
    ids = [f"P{i}" for i in range(12)]
    rng = np.random.default_rng(0)
    matrix = rng.normal(size=(12, 6)).astype(np.float32)
    split_by_id = {
        uid: ("train" if index < 8 else "val" if index < 10 else "test")
        for index, uid in enumerate(ids)
    }
    labels = {
        uid: ({"GO:0000001"} if index % 2 == 0 else {"GO:0000002"})
        for index, uid in enumerate(ids)
    }
    terms = ["GO:0000001", "GO:0000002"]
    kwargs = {
        "config_id": "A",
        "model_version": "test-A",
        "namespace": "MF",
        "ids": ids,
        "matrix": matrix,
        "split_by_id": split_by_id,
        "labels": labels,
        "terms": terms,
        "grid": {"hidden": [8], "dropout": [0.1], "lr": [0.01]},
        "seeds": [0, 1],
        "epochs": 5,
        "patience": 5,
        "min_positives": 1,
        "models_dir": tmp_path / "models",
        "predictions_dir": tmp_path / "pred",
        "logs_dir": tmp_path / "logs",
    }
    summary = run_mlp_config(**kwargs)
    assert summary["n_terms"] == 2
    assert summary["n_val"] == 2
    assert len(summary["seeds"]) == 2
    for seed in (0, 1):
        path = predictions_path(tmp_path / "pred", "A", "MF", seed)
        assert path.is_file()
        frame = pd.read_parquet(path)
        assert len(frame) == 24
        assert list(frame.columns) == PREDICTION_COLUMNS
        assert set(frame["split"]) == {"train", "val", "test"}
        assert frame["score"].between(0, 1).all()
    assert (tmp_path / "models" / "A" / "MF" / "checkpoint.pt").is_file()
    assert (tmp_path / "models" / "A" / "MF" / "metrics.json").is_file()
    assert (tmp_path / "logs" / "A" / "MF" / "grid_results.csv").is_file()

    before = pd.read_parquet(predictions_path(tmp_path / "pred", "A", "MF", 0))
    second = run_mlp_config(**kwargs)
    after = pd.read_parquet(predictions_path(tmp_path / "pred", "A", "MF", 0))
    assert second["seeds"] == summary["seeds"]
    assert np.allclose(before["score"], after["score"])


def _write_synthetic_dataset(tmp_path):
    split_by_id = {
        f"P{index}": ("train" if index < 6 else "val" if index < 9 else "test")
        for index in range(12)
    }
    labels = []
    for uniprot_id, term in (
        [("P0", "GO:1"), ("P1", "GO:1"), ("P2", "GO:1"), ("P3", "GO:1")]
        + [("P1", "GO:2"), ("P2", "GO:2"), ("P3", "GO:2"), ("P4", "GO:2")]
        + [("P2", "GO:3"), ("P3", "GO:3"), ("P4", "GO:3"), ("P5", "GO:3")]
        + [("P6", "GO:1"), ("P7", "GO:2"), ("P8", "GO:3")]
        + [("P9", "GO:1"), ("P10", "GO:1"), ("P11", "GO:1")]
    ):
        labels.append({"uniprot_id": uniprot_id, "go_id": term, "namespace": "MF", "is_negative": False})
    labels_path = tmp_path / "labels.parquet"
    pd.DataFrame(labels).to_parquet(labels_path, index=False)
    splits_path = tmp_path / "splits.parquet"
    pd.DataFrame(
        [{"uniprot_id": key, "split": value} for key, value in split_by_id.items()]
    ).to_parquet(splits_path, index=False)
    positive = {(row["uniprot_id"], row["go_id"]) for row in labels}
    ids = list(split_by_id)
    terms = ["GO:1", "GO:2", "GO:3"]
    scores_by_config = {
        "A": (0.55, 0.45),
        "B": (0.7, 0.3),
        "C": (0.6, 0.4),
        "D": (0.9, 0.1),
    }
    configs = [
        {"id": "A", "name": "sequence-only", "feature": "esm2", "model": "mlp"},
        {"id": "B", "name": "structure-only", "feature": "deepfri", "model": "go_head"},
        {"id": "C", "name": "ppi-only", "feature": "node2vec", "model": "mlp"},
        {"id": "D", "name": "fusion", "feature": "deepfri+graph", "model": "graphsage"},
    ]
    pred_dir = tmp_path / "pred"
    for config_id, (pos_score, neg_score) in scores_by_config.items():
        for seed in (0, 1):
            scores = np.zeros((len(ids), len(terms)), dtype=np.float32)
            for row, uniprot_id in enumerate(ids):
                for column, term in enumerate(terms):
                    is_positive = (uniprot_id, term) in positive
                    base = pos_score if is_positive else neg_score
                    # Only D separates val positives from negatives perfectly.
                    if config_id != "D" and split_by_id[uniprot_id] == "val" and not is_positive:
                        base = 0.98
                    scores[row, column] = base + (0.005 if seed == 1 else 0.0)
            frame = prediction_frame(
                ids, terms, scores, "MF", split_by_id, f"model-{config_id}"
            )
            save_predictions(frame, predictions_path(pred_dir, config_id, "MF", seed))
    return configs, pred_dir, labels_path, splits_path


def test_report_builds_tables_and_selects_best_on_val(tmp_path):
    configs, pred_dir, labels_path, splits_path = _write_synthetic_dataset(tmp_path)
    results_dir = tmp_path / "results"
    summary = build_report(
        configs,
        pred_dir,
        labels_path,
        splits_path,
        results_dir,
        namespaces=("MF",),
        seeds=(0, 1),
    )
    assert summary["best_config"] == "D"
    for name in ("metrics.csv", "ablation_table.md", "contribution.md"):
        assert (results_dir / name).is_file()
    table = pd.read_csv(results_dir / "metrics.csv")
    assert list(table.columns) == SUMMARY_COLUMNS
    assert len(table) == 8
    assert table["n_seeds"].eq(2).all()
    assert table.loc[(table["config"] == "D") & (table["split"] == "test"), "fmax_mean"].iloc[0] == pytest.approx(1.0)
    markdown = (results_dir / "ablation_table.md").read_text(encoding="utf-8")
    assert "sequence-only" in markdown and "±" in markdown
    contribution = (results_dir / "contribution.md").read_text(encoding="utf-8")
    assert "Chọn **D**" in contribution
    assert "ESM-2 8M embedding (mean pool)" in contribution

    aggregated = summarize(
        pd.DataFrame(
            [
                {
                    "config": "D",
                    "name": "fusion",
                    "namespace": "MF",
                    "split": "val",
                    "seed": seed,
                    "model_version": "m",
                    "fmax": 0.5 + 0.1 * seed,
                    "aupr": 0.4,
                    "smin": 0.6,
                    "n_proteins": 3,
                    "n_terms": 3,
                }
                for seed in (0, 1)
            ]
        )
    )
    row = aggregated.iloc[0]
    assert row["fmax_mean"] == pytest.approx(0.55)
    assert row["fmax_std"] == pytest.approx(0.05)
    assert select_best_config(aggregated)["config"] == "D"

    values = contribution_values(table)
    test_row = values[(values["namespace"] == "MF") & (values["split"] == "test")].iloc[0]
    d_fmax = table.loc[(table["config"] == "D") & (table["split"] == "test"), "fmax_mean"].iloc[0]
    b_fmax = table.loc[(table["config"] == "B") & (table["split"] == "test"), "fmax_mean"].iloc[0]
    assert test_row["ppi_fmax"] == pytest.approx(d_fmax - b_fmax)
    assert ablation_table_markdown(table).startswith("# PPD-19")


def test_select_best_config_uses_val_only():
    rows = []
    for config, val_fmax, test_fmax in (("A", 0.9, 0.1), ("B", 0.4, 0.99)):
        for split, fmax in (("val", val_fmax), ("test", test_fmax)):
            rows.append(
                {
                    "config": config,
                    "name": config,
                    "namespace": "MF",
                    "split": split,
                    "seed": 0,
                    "model_version": "m",
                    "fmax": fmax,
                    "aupr": 0.5,
                    "smin": 0.5,
                    "n_proteins": 3,
                    "n_terms": 3,
                }
            )
    summary = summarize(pd.DataFrame(rows))
    assert select_best_config(summary)["config"] == "A"
    contribution = contribution_markdown(summary, [{"id": "A", "name": "a"}, {"id": "B", "name": "b"}])
    assert "Chọn **A**" in contribution

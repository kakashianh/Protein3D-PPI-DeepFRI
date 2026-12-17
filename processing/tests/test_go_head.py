"""Tests for PPD-13. Small synthetic tables, no GPU needed."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from go_head.dataset import build_dataset, load_splits
from go_head.metrics import fmax
from go_head.model import load_checkpoint, predict_scores, save_checkpoint
from go_head.predict import predict_namespace
from go_head.train import TrainConfig, train_one

DIM = 8


def _write_tables(tmp_path, n_train=40, n_val=5, n_test=5, min_labels=None):
    rng = np.random.default_rng(0)
    n = n_train + n_val + n_test
    ids = [f"P{index:03d}" for index in range(n)]
    splits = ["train"] * n_train + ["val"] * n_val + ["test"] * n_test
    vectors = rng.normal(size=(n, DIM)).astype(np.float32)
    # Labels are a fixed function of the first two embedding values.
    labels = []
    for index, uniprot_id in enumerate(ids):
        if index % 7 == 0:
            continue  # protein without any positive label
        for term in range(5):
            if vectors[index, term % DIM] > -0.5:
                labels.append({"uniprot_id": uniprot_id, "go_id": f"GO:{term:07d}", "namespace": "MF"})

    rows = []
    for index, uniprot_id in enumerate(ids):
        rows.append(
            {
                "uniprot_id": uniprot_id,
                "embedding": vectors[index],
                "model_name": "DeepFRI-GCN-MF",
            }
        )
    embeddings = tmp_path / "embeddings"
    pd.DataFrame(rows).to_parquet(embeddings, index=False)
    splits_path = tmp_path / "splits.parquet"
    pd.DataFrame({"uniprot_id": ids, "split": splits}).to_parquet(splits_path, index=False)
    labels_path = tmp_path / "labels.parquet"
    pd.DataFrame(labels or [{"uniprot_id": "", "go_id": "", "namespace": "MF"}]).to_parquet(
        labels_path, index=False
    )
    return embeddings, splits_path, labels_path


def _dataset(tmp_path, **kwargs):
    embeddings, splits, labels = _write_tables(tmp_path)
    return build_dataset(embeddings, splits, labels, "MF", min_positives=1, **kwargs)


def test_overfit_50_proteins_loss_goes_to_zero(tmp_path):
    embeddings, splits, labels = _write_tables(tmp_path, n_train=45, n_val=5, n_test=0)
    dataset = build_dataset(
        embeddings, splits, labels, "MF", min_positives=1, allowed_splits=("train", "val")
    )
    assert len(dataset.uniprot_ids) == 50
    config = TrainConfig(hidden=32, dropout=0.0, lr=5e-3, epochs=300, patience=300)
    run = train_one(dataset, config, seed=0)
    assert run["history"][-1]["train_loss"] < 0.05


def test_protein_without_positive_labels_does_not_fail(tmp_path):
    dataset = _dataset(tmp_path)
    zero_rows = dataset.y.sum(axis=1) == 0
    assert zero_rows.any()
    run = train_one(dataset, TrainConfig(hidden=16, epochs=3, patience=3), seed=0)
    assert np.isfinite(run["val_fmax"])


def test_checkpoint_reload_gives_the_same_scores(tmp_path):
    dataset = _dataset(tmp_path)
    run = train_one(dataset, TrainConfig(hidden=16, epochs=5, patience=5), seed=0)
    model = run["model"]
    scores = predict_scores(model, dataset.X)
    assert scores.min() >= 0.0 and scores.max() <= 1.0
    meta = {"dim": dataset.dim, "hidden": 16, "dropout": 0.2, "terms": dataset.terms}
    path = tmp_path / "checkpoint.pt"
    save_checkpoint(path, model, meta)
    again, loaded = load_checkpoint(path)
    assert loaded["terms"] == dataset.terms
    assert np.allclose(scores, predict_scores(again, dataset.X), atol=1e-6)


def test_same_seed_gives_the_same_result(tmp_path):
    dataset = _dataset(tmp_path)
    config = TrainConfig(hidden=16, epochs=3, patience=3)
    first = train_one(dataset, config, seed=7)
    second = train_one(dataset, config, seed=7)
    assert first["history"] == second["history"]


def test_min_positives_drops_rare_terms(tmp_path):
    dataset = _dataset(tmp_path)
    filtered = build_dataset(*_write_tables(tmp_path), "MF", min_positives=100)
    assert dataset.terms
    assert filtered.terms == []
    assert filtered.y.shape == (len(filtered.uniprot_ids), 0)


def test_fmax_is_one_for_perfect_scores_and_nan_for_no_labels():
    # go_head.metrics re-exports evaluation.metrics.fmax (PPD-18, CAFA).
    y = np.array([[1, 0], [0, 1]])
    assert fmax(y, y.astype(np.float32))[0] == pytest.approx(1.0)
    with pytest.warns(UserWarning, match="no protein has a positive label"):
        value, threshold = fmax(np.zeros((2, 2)), np.zeros((2, 2)))
    assert np.isnan(value) and np.isnan(threshold)
    with pytest.raises(ValueError, match="2D matrices"):
        fmax(np.array([1, 0]), np.array([0.9, 0.1]))


def test_fmax_skips_proteins_without_labels():
    # The second protein has no true label, so its scores must not matter.
    y = np.array([[1, 0], [0, 0]])
    scores = np.array([[0.9, 0.1], [0.9, 0.9]], dtype=np.float32)
    assert fmax(y, scores)[0] == pytest.approx(1.0)
    # Predicting both terms gives precision 1/2, recall 1 -> F1 2/3.
    wrong = np.array([[0.1, 0.9]], dtype=np.float32)
    value, threshold = fmax(np.array([[1, 0]]), wrong)
    assert value == pytest.approx(2 / 3)
    assert threshold == 0.0


def test_load_splits_rejects_a_protein_in_two_splits(tmp_path):
    path = tmp_path / "splits.parquet"
    frame = pd.DataFrame({"uniprot_id": ["P1", "P2", "P1"], "split": ["train", "val", "test"]})
    frame.to_parquet(path, index=False)
    with pytest.raises(ValueError, match="more than one split: P1"):
        load_splits(path)
    frame = pd.DataFrame({"uniprot_id": ["P1"], "split": ["valid"]})
    frame.to_parquet(path, index=False)
    with pytest.raises(ValueError, match="unknown split 'valid'"):
        load_splits(path)


def test_negative_annotations_are_not_labels(tmp_path):
    embeddings, splits, labels = _write_tables(tmp_path)
    frame = pd.read_parquet(labels)
    extra = pd.DataFrame(
        [{"uniprot_id": "P000", "go_id": "GO:9999999", "namespace": "MF", "is_negative": True}]
    )
    pd.concat([frame, extra]).to_parquet(labels, index=False)
    dataset = build_dataset(embeddings, splits, labels, "MF", min_positives=1)
    assert "GO:9999999" not in dataset.terms


def test_test_split_never_enters_training_dataset(tmp_path):
    dataset = _dataset(tmp_path)
    assert set(dataset.splits) == {"train", "val"}


def test_build_dataset_rejects_overlapping_splits(tmp_path):
    embeddings, splits_path, labels_path = _write_tables(tmp_path)
    splits = pd.read_parquet(splits_path)
    # Add a duplicate row with another split to force the leak check.
    duplicate = splits.iloc[[0]].copy()
    duplicate["split"] = "val"
    pd.concat([splits, duplicate]).to_parquet(splits_path, index=False)
    with pytest.raises(ValueError, match="more than one split"):
        build_dataset(embeddings, splits_path, labels_path, "MF", min_positives=1)


def test_predict_rows_match_proteins_times_terms(tmp_path):
    embeddings, splits, labels = _write_tables(tmp_path)
    dataset = build_dataset(embeddings, splits, labels, "MF", min_positives=1, allowed_splits=("train", "val"))
    run = train_one(dataset, TrainConfig(hidden=16, epochs=2, patience=2), seed=0)
    meta = {"dim": dataset.dim, "hidden": 16, "dropout": 0.2, "terms": dataset.terms}
    with pytest.raises(FileNotFoundError, match="run 'go_head train' first"):
        predict_namespace(tmp_path / "missing", embeddings, splits, "MF", tmp_path / "preds")
    save_checkpoint(tmp_path / "models" / "MF" / "checkpoint.pt", run["model"], meta)
    summary = predict_namespace(tmp_path / "models", embeddings, splits, "MF", tmp_path / "preds")
    frame = pd.read_parquet(tmp_path / "preds" / "MF" / "predictions.parquet")
    assert summary["rows"] == 50 * len(dataset.terms)
    assert len(frame) == 50 * len(dataset.terms)
    assert list(frame.columns) == ["uniprot_id", "go_id", "score", "namespace", "split", "model_version"]
    assert frame["score"].between(0.0, 1.0).all()
    assert set(frame["split"]) == {"train", "val", "test"}
    assert np.isfinite(frame["score"].to_numpy()).all()

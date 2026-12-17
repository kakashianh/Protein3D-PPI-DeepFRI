"""Tests for PPD-18 metrics using the hand example and small tables."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from evaluation.evaluate import evaluate, load_labels, load_predictions
from evaluation.metrics import aupr, evaluate_matrices, fmax, smin

TERMS = ["A", "B", "C", "D"]
SCORES = {
    ("P1", "A"): 0.9, ("P1", "B"): 0.4, ("P1", "C"): 0.5, ("P1", "D"): 0.1,
    ("P2", "A"): 0.2, ("P2", "B"): 0.7, ("P2", "C"): 0.6, ("P2", "D"): 0.5,
    ("P3", "A"): 0.1, ("P3", "B"): 0.3, ("P3", "C"): 0.8, ("P3", "D"): 0.6,
}


def _matrices():
    y = np.array([[True, True, False, False], [False, True, False, False], [False, False, True, False]])
    s = np.array(
        [[0.9, 0.4, 0.5, 0.1], [0.2, 0.7, 0.6, 0.5], [0.1, 0.3, 0.8, 0.6]], dtype=np.float32
    )
    return y, s


def test_metrics_match_hand_example():
    y, s = _matrices()
    assert fmax(y, s) == pytest.approx((10 / 11, 0.61), abs=1e-6)
    assert aupr(y, s, "micro") == pytest.approx(0.875, abs=1e-6)
    assert aupr(y, s, "macro") == pytest.approx(17 / 18, abs=1e-6)
    assert smin(y, s) == pytest.approx((1 / 6, 0.61), abs=1e-6)
    result = evaluate_matrices(y, s)
    assert result["n_proteins"] == 3 and result["n_terms"] == 4
    assert result["fmax"] == pytest.approx(10 / 11, abs=1e-6)
    assert result["smin"] == pytest.approx(1 / 6, abs=1e-6)


def test_fmax_precision_uses_only_proteins_with_a_prediction():
    # At t=0.9 only P1 predicts (term A, correct): precision = 1, recall = 1/2.
    # Averaging precision over both proteins would wrongly give F1 = 1/2.
    y = np.array([[True, False], [False, True]])
    s = np.array([[0.9, 0.8], [0.7, 0.1]], dtype=np.float32)
    value, _ = fmax(y, s)
    assert value == pytest.approx(2 / 3, abs=1e-6)


def test_perfect_prediction_gives_fmax_aupr_one_and_smin_zero():
    y = np.array([[True, False, True], [False, True, False]])
    s = y.astype(np.float32)
    assert fmax(y, s)[0] == pytest.approx(1.0)
    assert aupr(y, s, "micro") == pytest.approx(1.0)
    assert aupr(y, s, "macro") == pytest.approx(1.0)
    assert smin(y, s)[0] == pytest.approx(0.0, abs=1e-9)


def test_random_scores_give_low_aupr_and_fmax():
    rng = np.random.default_rng(0)
    y = rng.random((20, 15)) < 0.15
    y[:, 0] = y[:, 0] | ~y.any(axis=1)
    s = rng.random(y.shape).astype(np.float32)
    assert aupr(y, s, "micro") < 0.35
    assert aupr(y, s, "macro") < 0.35
    assert fmax(y, s)[0] < 0.55
    assert smin(y, s)[0] > 0.5


def test_empty_input_returns_nan_with_warning():
    y = np.zeros((3, 4), dtype=bool)
    s = np.full((3, 4), 0.5, dtype=np.float32)
    with pytest.warns(UserWarning, match="no protein has a positive label"):
        value, threshold = fmax(y, s)
    assert np.isnan(value) and np.isnan(threshold)
    with pytest.warns(UserWarning):
        assert np.isnan(aupr(y, s))
    with pytest.warns(UserWarning):
        assert np.isnan(smin(y, s)[0])
    with pytest.warns(UserWarning):
        result = evaluate_matrices(np.zeros((0, 0), dtype=bool), np.zeros((0, 0), dtype=np.float32))
    assert np.isnan(result["fmax"]) and result["n_proteins"] == 0


def test_bad_inputs_raise():
    with pytest.raises(ValueError, match="2D matrices"):
        fmax(np.array([1, 0]), np.array([0.9, 0.1]))
    y, s = _matrices()
    with pytest.raises(ValueError, match="shape mismatch"):
        fmax(y, s[:, :2])
    with pytest.raises(ValueError, match="non-finite"):
        broken = s.copy()
        broken[0, 0] = np.nan
        fmax(y, broken)
    with pytest.raises(ValueError, match="average must be"):
        aupr(y, s, "weighted")


def test_protein_without_label_is_excluded_and_counted():
    y = pd.DataFrame(
        [
            {"uniprot_id": "P1", "go_id": "A"},
            {"uniprot_id": "P1", "go_id": "B"},
            {"uniprot_id": "P2", "go_id": "B"},
            {"uniprot_id": "P3", "go_id": "C"},
        ]
    )
    pred_rows = [
        {"uniprot_id": protein, "go_id": term, "score": score, "namespace": "MF", "model_version": "m1"}
        for (protein, term), score in SCORES.items()
    ]
    # P4 has predictions but no label: it must not change the metrics.
    pred_rows += [{"uniprot_id": "P4", "go_id": term, "score": 0.99, "namespace": "MF", "model_version": "m1"} for term in TERMS]
    pred = pd.DataFrame(pred_rows)
    splits = pd.DataFrame({"uniprot_id": ["P1", "P2", "P3", "P4"], "split": ["test"] * 4})
    result = evaluate(pred, y, "MF", split="test", splits=splits)
    assert result["n_proteins"] == 3
    assert result["n_proteins_no_label"] == 1
    assert result["n_terms"] == 4
    assert result["fmax"] == pytest.approx(10 / 11, abs=1e-6)
    assert result["aupr"] == pytest.approx(0.875, abs=1e-6)
    assert result["smin"] == pytest.approx(1 / 6, abs=1e-6)
    assert result["model"] == "m1"


def test_evaluate_drops_negative_labels_and_checks_splits(tmp_path):
    labels = pd.DataFrame(
        [
            {"uniprot_id": "P1", "go_id": "A", "namespace": "MF", "is_negative": False},
            {"uniprot_id": "P1", "go_id": "B", "namespace": "MF", "is_negative": True},
        ]
    )
    pred = pd.DataFrame(
        [
            {"uniprot_id": "P1", "go_id": "A", "score": 0.9, "namespace": "MF"},
            {"uniprot_id": "P1", "go_id": "B", "score": 0.1, "namespace": "MF"},
        ]
    )
    result = evaluate(pred, labels, "MF", split="test", splits={"P1": "test"})
    assert result["fmax"] == pytest.approx(1.0)
    assert result["n_terms"] == 2

    pred["model_version"] = ["m1", "m2"]
    with pytest.raises(ValueError, match="several model_version"):
        evaluate(pred, labels, "MF", split="test", splits={"P1": "test"})
    with pytest.raises(ValueError, match="unknown split 'valid'"):
        evaluate(pred, labels, "MF", split="test", splits={"P1": "valid"})
    with pytest.raises(ValueError, match="more than one split"):
        evaluate(
            pred,
            labels,
            "MF",
            split="test",
            splits=pd.DataFrame({"uniprot_id": ["P1", "P1"], "split": ["train", "test"]}),
        )


def test_split_filter_and_missing_predictions(tmp_path):
    labels_path = tmp_path / "labels.parquet"
    pd.DataFrame(
        [
            {"uniprot_id": "P1", "go_id": "A", "namespace": "MF", "is_negative": False},
            {"uniprot_id": "P2", "go_id": "B", "namespace": "MF", "is_negative": False},
            {"uniprot_id": "P2", "go_id": "C", "namespace": "MF", "is_negative": True},
            {"uniprot_id": "P2", "go_id": "C", "namespace": "BP", "is_negative": False},
        ]
    ).to_parquet(labels_path, index=False)
    labels = load_labels(labels_path, "mf")
    assert set(map(tuple, labels.to_numpy())) == {("P1", "A"), ("P2", "B")}

    pred_dir = tmp_path / "preds" / "MF"
    pred_dir.mkdir(parents=True)
    pd.DataFrame(
        [
            {"uniprot_id": "P1", "go_id": "A", "score": 0.9, "namespace": "MF", "split": "test", "model_version": "m1"},
            {"uniprot_id": "P1", "go_id": "B", "score": 0.1, "namespace": "MF", "split": "test", "model_version": "m1"},
            {"uniprot_id": "P2", "go_id": "A", "score": 0.2, "namespace": "MF", "split": "test", "model_version": "m1"},
            {"uniprot_id": "P2", "go_id": "B", "score": 0.8, "namespace": "MF", "split": "test", "model_version": "m1"},
        ]
    ).to_parquet(pred_dir / "predictions.parquet", index=False)
    pred = load_predictions(tmp_path / "preds", model_version="m1")
    assert len(pred) == 4
    assert load_predictions(tmp_path / "preds", model_version="other").empty

    splits = pd.DataFrame({"uniprot_id": ["P1", "P2", "P3"], "split": ["test", "test", "val"]})
    result = evaluate(pred, labels, "MF", split="test", splits=splits)
    assert result["n_proteins"] == 2
    assert result["fmax"] == pytest.approx(1.0)

    with pytest.raises(ValueError, match="without predictions"):
        evaluate(pred, labels, "MF", split="val", splits=splits)

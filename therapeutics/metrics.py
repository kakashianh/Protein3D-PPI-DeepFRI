"""Binary classification and regression metrics for PPD-22."""

from __future__ import annotations

import warnings

import numpy as np


def _check_vectors(y_true, y_score, name: str = "input") -> tuple[np.ndarray, np.ndarray]:
    true = np.asarray(y_true).ravel()
    score = np.asarray(y_score, dtype=np.float64).ravel()
    if true.shape != score.shape:
        raise ValueError(f"{name}: shape mismatch {true.shape} vs {score.shape}")
    if true.size == 0:
        raise ValueError(f"{name}: empty input")
    if not np.isfinite(score).all():
        raise ValueError(f"{name}: scores contain non-finite values")
    return true.astype(int), score


def binary_aupr(y_true, y_score) -> float:
    """Average precision (area under the precision-recall curve)."""

    from sklearn.metrics import average_precision_score

    true, score = _check_vectors(y_true, y_score, "aupr")
    if len(set(true.tolist())) < 2:
        warnings.warn("aupr: y_true has a single class, returning nan")
        return float("nan")
    return float(average_precision_score(true, score))


def binary_roc_auc(y_true, y_score) -> float:
    from sklearn.metrics import roc_auc_score

    true, score = _check_vectors(y_true, y_score, "roc_auc")
    if len(set(true.tolist())) < 2:
        warnings.warn("roc_auc: y_true has a single class, returning nan")
        return float("nan")
    return float(roc_auc_score(true, score))


def binary_fmax(y_true, y_score) -> float:
    """Best F1 over all thresholds (same idea as Fmax in PPD-18)."""

    from sklearn.metrics import precision_recall_curve

    true, score = _check_vectors(y_true, y_score, "fmax")
    if len(set(true.tolist())) < 2:
        warnings.warn("fmax: y_true has a single class, returning nan")
        return float("nan")
    precision, recall, _ = precision_recall_curve(true, score)
    denominator = precision + recall
    with np.errstate(divide="ignore", invalid="ignore"):
        f1 = np.where(denominator > 0, 2 * precision * recall / denominator, 0.0)
    return float(np.max(f1))


def binary_metrics(y_true, y_score, threshold: float = 0.5) -> dict:
    """AUPR, ROC-AUC, Fmax and F1/precision/recall at a fixed threshold."""

    from sklearn.metrics import accuracy_score, precision_score, recall_score, f1_score

    true, score = _check_vectors(y_true, y_score, "binary_metrics")
    predicted = (score >= float(threshold)).astype(int)
    return {
        "aupr": binary_aupr(true, score),
        "roc_auc": binary_roc_auc(true, score),
        "fmax": binary_fmax(true, score),
        "f1": float(f1_score(true, predicted, zero_division=0)),
        "precision": float(precision_score(true, predicted, zero_division=0)),
        "recall": float(recall_score(true, predicted, zero_division=0)),
        "accuracy": float(accuracy_score(true, predicted)),
        "threshold": float(threshold),
        "n": int(true.size),
    }


def regression_metrics(y_true, y_pred) -> dict:
    """RMSE, MAE and Pearson correlation."""

    true, predicted = _check_vectors(y_true, y_pred, "regression_metrics")
    error = predicted - true
    rmse = float(np.sqrt(np.mean(error**2)))
    mae = float(np.mean(np.abs(error)))
    if np.std(true) == 0 or np.std(predicted) == 0:
        pearson = float("nan")
    else:
        pearson = float(np.corrcoef(true, predicted)[0, 1])
    return {
        "rmse": rmse,
        "mae": mae,
        "pearson": pearson,
        "n": int(true.size),
    }

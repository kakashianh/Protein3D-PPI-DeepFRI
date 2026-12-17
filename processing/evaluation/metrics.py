"""CAFA metrics: Fmax, AUPR and Smin (PPD-18).

All three metrics follow the same rule: proteins without a positive label are
not in the denominator. Scores are proteins x GO terms matrices in [0, 1].
"""

from __future__ import annotations

import warnings

import numpy as np

METRIC_VERSION = "ppd18-1.0"
AUPR_MODES = ("micro", "macro")


def _prepare(y_true, y_score) -> tuple[np.ndarray, np.ndarray]:
    true = np.asarray(y_true, dtype=bool)
    score = np.asarray(y_score, dtype=np.float32)
    if true.ndim != 2 or score.ndim != 2:
        raise ValueError("labels and scores must be 2D matrices")
    if true.shape != score.shape:
        raise ValueError(f"shape mismatch: labels {true.shape}, scores {score.shape}")
    if not np.isfinite(score).all():
        raise ValueError("scores contain non-finite values")
    has_label = true.any(axis=1)
    return true[has_label], score[has_label]


def _thresholds(step: float) -> np.ndarray:
    if step <= 0 or step > 1:
        raise ValueError(f"step must be in (0, 1], got {step}")
    return np.arange(0.0, 1.0 + step / 2.0, step)


def _empty() -> tuple[np.ndarray, np.ndarray]:
    return np.zeros((0, 0), dtype=bool), np.zeros((0, 0), dtype=np.float32)


def fmax(y_true, y_score, step: float = 0.01) -> tuple[float, float]:
    """Return ``(fmax, best_threshold)``.

    Precision and recall are averaged over proteins with at least one true
    label. A protein with no predicted term above the threshold counts as
    precision 0 and recall 0.
    """

    true, score = _prepare(y_true, y_score)
    if true.shape[0] == 0:
        warnings.warn("fmax: no protein has a positive label, returning nan")
        return float("nan"), float("nan")

    best_f1 = 0.0
    best_threshold = 0.0
    for threshold in _thresholds(step):
        predicted = score >= threshold
        tp = (predicted & true).sum(axis=1).astype(np.float64)
        fp = (predicted & ~true).sum(axis=1).astype(np.float64)
        fn = (~predicted & true).sum(axis=1).astype(np.float64)
        with np.errstate(divide="ignore", invalid="ignore"):
            precision = np.where(tp + fp > 0, tp / (tp + fp), 0.0)
            recall = np.where(tp + fn > 0, tp / (tp + fn), 0.0)
        mean_precision = float(precision.mean())
        mean_recall = float(recall.mean())
        if mean_precision + mean_recall == 0:
            continue
        f1 = 2 * mean_precision * mean_recall / (mean_precision + mean_recall)
        if f1 > best_f1:
            best_f1 = f1
            best_threshold = float(threshold)
    return best_f1, best_threshold


def aupr(y_true, y_score, average: str = "micro") -> float:
    """Average precision (area under the precision-recall curve).

    ``average="micro"`` pools all protein x term pairs (CAFA default).
    ``average="macro"`` averages the per-protein average precision.
    """

    from sklearn.metrics import average_precision_score

    if average not in AUPR_MODES:
        raise ValueError(f"average must be one of {AUPR_MODES}, got {average!r}")
    true, score = _prepare(y_true, y_score)
    if true.shape[0] == 0 or true.shape[1] == 0:
        warnings.warn("aupr: no protein has a positive label, returning nan")
        return float("nan")
    if average == "micro":
        return float(average_precision_score(true.ravel(), score.ravel()))
    return float(
        np.mean([average_precision_score(row_true, row_score) for row_true, row_score in zip(true, score)])
    )


def smin(y_true, y_score, step: float = 0.01) -> tuple[float, float]:
    """Return ``(smin, best_threshold)`` following the CAFA formula.

    ``ru(t)`` is the mean fraction of true terms not predicted ("remaining
    uncertainty") and ``mi(t)`` is the mean number of predicted terms that
    are not true ("misinformation").
    """

    true, score = _prepare(y_true, y_score)
    if true.shape[0] == 0:
        warnings.warn("smin: no protein has a positive label, returning nan")
        return float("nan"), float("nan")

    true_count = true.sum(axis=1).astype(np.float64)  # every kept protein has >= 1
    best_s = float("inf")
    best_threshold = 0.0
    for threshold in _thresholds(step):
        predicted = score >= threshold
        uncovered = (true & ~predicted).sum(axis=1) / true_count
        misinformation = (predicted & ~true).sum(axis=1).astype(np.float64)
        ru = float(uncovered.mean())
        mi = float(misinformation.mean())
        value = float(np.hypot(ru, mi))
        if value < best_s:
            best_s = value
            best_threshold = float(threshold)
    return best_s, best_threshold


def evaluate_matrices(y_true, y_score, step: float = 0.01, aupr_mode: str = "micro") -> dict:
    """Run the three metrics on label and score matrices."""

    true, score = _prepare(y_true, y_score)
    if true.shape[0] == 0 or true.shape[1] == 0:
        warnings.warn("evaluate_matrices: no labelled protein or term, returning nan")
        return {
            "fmax": float("nan"),
            "threshold_fmax": float("nan"),
            "aupr": float("nan"),
            "smin": float("nan"),
            "threshold_smin": float("nan"),
            "n_proteins": 0,
            "n_terms": int(true.shape[1]),
        }
    fmax_value, fmax_threshold = fmax(true, score, step)
    smin_value, smin_threshold = smin(true, score, step)
    return {
        "fmax": fmax_value,
        "threshold_fmax": fmax_threshold,
        "aupr": aupr(true, score, aupr_mode),
        "smin": smin_value,
        "threshold_smin": smin_threshold,
        "n_proteins": int(true.shape[0]),
        "n_terms": int(true.shape[1]),
    }

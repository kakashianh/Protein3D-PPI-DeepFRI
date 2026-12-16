"""Fmax used for early stopping and model selection (PPD-18 will own metrics).

Definition follows the PPD-18 plan: sweep threshold t from 0 to 1 with step
0.01, average precision and recall over proteins, take the best F1.
"""

from __future__ import annotations

import numpy as np


def fmax(y_true, y_score, step: float = 0.01) -> tuple[float, float]:
    """Return ``(fmax, best_threshold)`` for binary label and score matrices.

    Both matrices are proteins x GO terms. Precision and recall are averaged
    over the proteins that have at least one true label; a protein with no
    predicted term above the threshold counts as precision 0 and recall 0.
    """

    true = np.asarray(y_true, dtype=bool)
    score = np.asarray(y_score, dtype=np.float32)
    if true.ndim != 2 or score.ndim != 2:
        raise ValueError("labels and scores must be 2D matrices")
    if true.shape != score.shape:
        raise ValueError(f"shape mismatch: labels {true.shape}, scores {score.shape}")
    has_label = true.any(axis=1)
    if not has_label.any():
        return 0.0, 0.0
    true = true[has_label]
    score = score[has_label]

    best_f1 = 0.0
    best_threshold = 0.0
    thresholds = np.arange(0.0, 1.0 + step / 2.0, step)
    for threshold in thresholds:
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

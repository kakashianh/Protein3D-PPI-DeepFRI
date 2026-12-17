"""Join predictions and labels, then evaluate per namespace and split."""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from .metrics import AUPR_MODES, METRIC_VERSION, evaluate_matrices

NAMESPACES = ("MF", "BP", "CC")
SPLITS = ("train", "val", "test")


def load_labels(path: Path, namespace: str) -> pd.DataFrame:
    """Positive GO labels of one namespace from ``go_annotations_filtered``."""

    frame = pd.read_parquet(path)
    for column in ("uniprot_id", "go_id", "namespace"):
        if column not in frame.columns:
            raise ValueError(f"labels file has no '{column}' column")
    namespace = namespace.upper()
    frame = frame[frame["namespace"].astype(str).str.upper() == namespace]
    if "is_negative" in frame.columns:
        frame = frame[~frame["is_negative"].eq(True)]
    return frame[["uniprot_id", "go_id"]].drop_duplicates().reset_index(drop=True)


def load_predictions(path: Path, model_version: str | None = None) -> pd.DataFrame:
    """Read one predictions file or every ``{namespace}/predictions.parquet`` in a folder."""

    path = Path(path)
    if path.is_dir():
        files = sorted(path.glob("*/predictions.parquet"))
        if not files:
            raise FileNotFoundError(f"no */predictions.parquet under {path}")
        frames = [pd.read_parquet(file) for file in files]
        frame = pd.concat(frames, ignore_index=True)
    else:
        frame = pd.read_parquet(path)
    for column in ("uniprot_id", "go_id", "score"):
        if column not in frame.columns:
            raise ValueError(f"predictions have no '{column}' column")
    if model_version is not None:
        if "model_version" not in frame.columns:
            raise ValueError("predictions have no 'model_version' column")
        frame = frame[frame["model_version"] == model_version]
    if frame.duplicated(["uniprot_id", "go_id"]).any():
        raise ValueError("predictions have duplicate (uniprot_id, go_id) pairs")
    return frame.reset_index(drop=True)


def _split_proteins(splits: pd.DataFrame | dict) -> dict[str, set[str]]:
    if isinstance(splits, dict):
        mapping = splits.items()
    else:
        if not {"uniprot_id", "split"}.issubset(splits.columns):
            raise ValueError("splits must have 'uniprot_id' and 'split' columns")
        mapping = zip(splits["uniprot_id"], splits["split"])
    result: dict[str, set[str]] = {}
    seen: dict[str, str] = {}
    for uniprot_id, split in mapping:
        uniprot_id, split = str(uniprot_id), str(split)
        if split not in SPLITS:
            raise ValueError(f"unknown split {split!r}; expected one of {SPLITS}")
        other = seen.setdefault(uniprot_id, split)
        if other != split:
            raise ValueError(f"protein {uniprot_id} is in more than one split")
        result.setdefault(split, set()).add(uniprot_id)
    return result


def evaluate(
    pred_df: pd.DataFrame,
    label_df: pd.DataFrame,
    namespace: str,
    split: str = "test",
    splits: pd.DataFrame | dict | None = None,
    aupr_mode: str = "micro",
    step: float = 0.01,
) -> dict:
    """Compute Fmax, AUPR and Smin for one namespace and split.

    Proteins in the split without predictions raise ``ValueError``. Proteins
    without a positive label stay out of the metric denominators and are
    counted in ``n_proteins_no_label``.
    """

    namespace = namespace.upper()
    if split not in SPLITS:
        raise ValueError(f"unknown split {split!r}; expected one of {SPLITS}")
    if aupr_mode not in AUPR_MODES:
        raise ValueError(f"unknown aupr mode {aupr_mode!r}; expected one of {AUPR_MODES}")
    for column in ("uniprot_id", "go_id", "score"):
        if column not in pred_df.columns:
            raise ValueError(f"pred_df has no '{column}' column")
    for column in ("uniprot_id", "go_id"):
        if column not in label_df.columns:
            raise ValueError(f"label_df has no '{column}' column")

    pred = pred_df
    if "namespace" in pred.columns:
        pred = pred[pred["namespace"].astype(str).str.upper() == namespace]
    label = label_df
    if "namespace" in label.columns:
        label = label[label["namespace"].astype(str).str.upper() == namespace]
    if "is_negative" in label.columns:
        label = label[~label["is_negative"].eq(True)]
    label = label[["uniprot_id", "go_id"]]

    if splits is not None:
        proteins = sorted(_split_proteins(splits).get(split, set()))
        if proteins and not set(proteins).issubset(set(pred["uniprot_id"].astype(str))):
            raise ValueError(f"{namespace}/{split}: split proteins without predictions")
        pred = pred[pred["uniprot_id"].astype(str).isin(proteins)]
    else:
        if "split" not in pred.columns:
            raise ValueError("pass splits or give pred_df a 'split' column")
        pred = pred[pred["split"].astype(str) == split]
        proteins = sorted(set(pred["uniprot_id"].astype(str)))

    protein_index = {uniprot_id: index for index, uniprot_id in enumerate(proteins)}
    label = label[label["uniprot_id"].astype(str).isin(protein_index)]
    terms = sorted(set(label["go_id"].astype(str)) | set(pred["go_id"].astype(str)))
    term_index = {term: index for index, term in enumerate(terms)}

    n_proteins, n_terms = len(proteins), len(terms)
    y_true = np.zeros((n_proteins, n_terms), dtype=bool)
    y_score = np.zeros((n_proteins, n_terms), dtype=np.float32)
    if n_proteins and n_terms:
        rows = label["uniprot_id"].astype(str).map(protein_index).to_numpy()
        cols = label["go_id"].astype(str).map(term_index).to_numpy()
        y_true[rows, cols] = True
        pred_rows = pred["uniprot_id"].astype(str).map(protein_index)
        pred_cols = pred["go_id"].astype(str).map(term_index)
        inside = pred_rows.notna() & pred_cols.notna()
        y_score[
            pred_rows[inside].astype(int).to_numpy(), pred_cols[inside].astype(int).to_numpy()
        ] = pred.loc[inside, "score"].to_numpy(dtype=np.float32)
    elif n_proteins:
        warnings.warn(f"{namespace}/{split}: no GO term found, returning nan")

    metrics = evaluate_matrices(y_true, y_score, step=step, aupr_mode=aupr_mode)
    labelled = int(y_true.any(axis=1).sum()) if n_proteins else 0
    models = list(pred["model_version"].dropna().unique()) if "model_version" in pred.columns else []
    if len(models) > 1:
        raise ValueError(f"{namespace}/{split}: several model_version values, pass one")
    return {
        "model": str(models[0]) if models else "unknown",
        "namespace": namespace,
        "split": split,
        "fmax": metrics["fmax"],
        "aupr": metrics["aupr"],
        "smin": metrics["smin"],
        "n_proteins": labelled,
        "n_proteins_no_label": n_proteins - labelled,
        "n_terms": metrics["n_terms"],
        "threshold_fmax": metrics["threshold_fmax"],
        "threshold_smin": metrics["threshold_smin"],
        "aupr_mode": aupr_mode,
        "metric_version": METRIC_VERSION,
    }

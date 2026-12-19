"""Shared data helpers for the PPD-19 ablation configurations."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from evaluation import load_labels
from go_head.dataset import NamespaceDataset, load_splits
from go_head.predict import PREDICTION_COLUMNS

NAMESPACES = ("MF", "BP", "CC")
SPLITS = ("train", "val", "test")


def load_split_map(path: Path) -> dict[str, str]:
    """Map uniprot_id -> split from the PPD-9 split table."""

    return load_splits(path)


def load_positive_labels(labels_path: Path, namespace: str) -> pd.DataFrame:
    """Positive labels of one namespace: ``uniprot_id, go_id``."""

    return load_labels(labels_path, namespace.upper())


def label_sets(label_frame: pd.DataFrame) -> dict[str, set[str]]:
    """Map uniprot_id -> set of GO terms."""

    result: dict[str, set[str]] = {}
    for uniprot_id, go_id in zip(label_frame["uniprot_id"], label_frame["go_id"]):
        result.setdefault(str(uniprot_id), set()).add(str(go_id))
    return result


def select_terms(
    label_frame: pd.DataFrame,
    train_proteins: set[str] | list[str],
    min_positives: int = 3,
) -> list[str]:
    """GO terms with at least ``min_positives`` train proteins (same rule as PPD-13)."""

    if min_positives < 1:
        raise ValueError(f"min_positives must be at least 1, got {min_positives}")
    for column in ("uniprot_id", "go_id"):
        if column not in label_frame.columns:
            raise ValueError(f"label frame has no '{column}' column")
    frame = label_frame
    frame = frame[frame["uniprot_id"].astype(str).isin({str(value) for value in train_proteins})]
    counts = frame.groupby(frame["go_id"].astype(str)).size()
    terms = sorted(term for term, count in counts.items() if int(count) >= min_positives)
    if not terms:
        raise ValueError(f"no GO term has at least {min_positives} train positives")
    return terms


def build_mlp_dataset(
    ids: list[str],
    matrix: np.ndarray,
    split_by_id: dict[str, str],
    labels: dict[str, set[str]],
    terms: list[str],
    namespace: str,
    min_positives: int = 3,
) -> NamespaceDataset:
    """Train/val arrays for one MLP config; test proteins never enter the dataset."""

    ids = [str(value) for value in ids]
    matrix = np.asarray(matrix, dtype=np.float32)
    if matrix.ndim != 2 or len(ids) != matrix.shape[0]:
        raise ValueError("embedding matrix does not match the protein IDs")
    if len(set(ids)) != len(ids):
        raise ValueError("duplicate uniprot_id values")
    if not terms:
        raise ValueError(f"{namespace}: no GO term selected")
    if len(set(terms)) != len(terms):
        raise ValueError(f"{namespace}: duplicate GO terms")
    if not np.isfinite(matrix).all():
        raise ValueError(f"{namespace}: embedding has non-finite values")
    keep = [index for index, uniprot_id in enumerate(ids) if split_by_id.get(uniprot_id) in ("train", "val")]
    if not keep:
        raise ValueError(f"{namespace}: no train/val protein")
    kept_ids = [ids[index] for index in keep]
    kept_matrix = matrix[keep]
    split_array = np.array([split_by_id[uniprot_id] for uniprot_id in kept_ids], dtype=object)
    if not (split_array == "train").any() or not (split_array == "val").any():
        raise ValueError(f"{namespace}: train or val split is empty")
    term_index = {term: index for index, term in enumerate(terms)}
    y = np.zeros((len(kept_ids), len(terms)), dtype=np.float32)
    for row, uniprot_id in enumerate(kept_ids):
        for term in labels.get(uniprot_id, set()):
            column = term_index.get(term)
            if column is not None:
                y[row, column] = 1.0
    return NamespaceDataset(
        namespace=namespace.upper(),
        uniprot_ids=kept_ids,
        splits=split_array,
        X=kept_matrix,
        y=y,
        terms=list(terms),
        min_positives=min_positives,
    )


def prediction_frame(
    ids: list[str],
    terms: list[str],
    scores: np.ndarray,
    namespace: str,
    split_by_id: dict[str, str],
    model_version: str,
) -> pd.DataFrame:
    """Predictions in the PPD-18 format (one row per protein and GO term)."""

    ids = [str(value) for value in ids]
    terms = [str(value) for value in terms]
    scores = np.asarray(scores, dtype=np.float64)
    if scores.shape != (len(ids), len(terms)):
        raise ValueError(f"{namespace}: score shape {scores.shape} does not match model terms")
    if not np.isfinite(scores).all() or (scores.size and (scores.min() < 0 or scores.max() > 1)):
        raise ValueError(f"{namespace}: scores contain non-finite values or leave [0, 1]")
    missing = [uniprot_id for uniprot_id in ids if uniprot_id not in split_by_id]
    if missing:
        raise ValueError(f"{namespace}: proteins missing from splits: {', '.join(missing[:5])}")
    frame = pd.DataFrame(
        {
            "uniprot_id": [uniprot_id for uniprot_id in ids for _ in terms],
            "go_id": terms * len(ids),
            "score": scores.reshape(-1),
            "namespace": namespace.upper(),
            "split": [split_by_id[uniprot_id] for uniprot_id in ids for _ in terms],
            "model_version": model_version,
        }
    )
    if frame.duplicated(["uniprot_id", "go_id"]).any():
        raise ValueError(f"{namespace}: predictions have duplicate (uniprot_id, go_id) pairs")
    return frame[PREDICTION_COLUMNS]


def save_predictions(frame: pd.DataFrame, path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(path, index=False)


def predictions_path(predictions_dir: Path, config_id: str, namespace: str, seed: int) -> Path:
    return (
        Path(predictions_dir)
        / config_id.upper()
        / namespace.upper()
        / f"predictions_seed{seed}.parquet"
    )


def pad_predictions(pred: pd.DataFrame, terms: list[str]) -> pd.DataFrame:
    """Add score 0 rows so every protein has a score for every fixed GO term."""

    for column in PREDICTION_COLUMNS:
        if column not in pred.columns:
            raise ValueError(f"predictions have no '{column}' column")
    frame = pred.copy()
    for column in ("uniprot_id", "go_id", "namespace", "split", "model_version"):
        frame[column] = frame[column].astype(str)
    if frame.duplicated(["uniprot_id", "go_id"]).any():
        raise ValueError("predictions have duplicate (uniprot_id, go_id) pairs")
    if frame.empty:
        raise ValueError("predictions are empty")
    terms = [str(term) for term in terms]
    if len(set(terms)) != len(terms) or not terms:
        raise ValueError("fixed GO term list is empty or has duplicates")
    outside = set(frame["go_id"]) - set(terms)
    if outside:
        raise ValueError(
            f"predictions contain GO terms outside the fixed set: {', '.join(sorted(outside)[:5])}"
        )
    ids = list(dict.fromkeys(frame["uniprot_id"]))
    split_by_id = dict(zip(frame["uniprot_id"], frame["split"]))
    namespace = frame["namespace"].iloc[0]
    model_version = frame["model_version"].iloc[0]
    existing = set(zip(frame["uniprot_id"], frame["go_id"]))
    missing = [(uniprot_id, term) for uniprot_id in ids for term in terms if (uniprot_id, term) not in existing]
    if missing:
        extra = pd.DataFrame(
            {
                "uniprot_id": [uniprot_id for uniprot_id, _ in missing],
                "go_id": [term for _, term in missing],
                "score": 0.0,
                "namespace": namespace,
                "split": [split_by_id[uniprot_id] for uniprot_id, _ in missing],
                "model_version": model_version,
            }
        )
        frame = pd.concat([frame, extra], ignore_index=True)
    frame = frame.sort_values(["uniprot_id", "go_id"]).reset_index(drop=True)
    return frame[PREDICTION_COLUMNS]


def common_proteins(split_by_id: dict[str, str], protein_sets: list[set[str]]) -> list[str]:
    """Proteins present in the split table and in every given prediction file."""

    common = set(split_by_id)
    for values in protein_sets:
        common &= {str(value) for value in values}
    if not common:
        raise ValueError("configurations share no protein")
    return sorted(common)


def common_split_map(split_by_id: dict[str, str], proteins: list[str]) -> dict[str, str]:
    mapping = {str(protein): split_by_id[str(protein)] for protein in proteins}
    for split in SPLITS:
        if not any(value == split for value in mapping.values()):
            raise ValueError(f"common protein set has no '{split}' protein")
    return mapping


def validate_alignment(
    predictions_by_config: dict[str, pd.DataFrame],
    split_map: dict[str, str],
    fixed_terms: list[str],
    label_frame: pd.DataFrame,
    namespace: str,
) -> dict:
    """Check that every configuration is evaluated on the same proteins and GO terms."""

    expected = {
        split: {str(uid) for uid, value in split_map.items() if value == split}
        for split in SPLITS
    }
    term_set = {str(term) for term in fixed_terms}
    label_ids = {str(value) for value in label_frame["uniprot_id"]}
    missing_label_terms = {
        str(term)
        for term in label_frame.loc[label_frame["uniprot_id"].astype(str).isin(set(split_map)), "go_id"]
    } - term_set
    if missing_label_terms:
        raise ValueError(
            f"{namespace}: fixed term set misses labels: {', '.join(sorted(missing_label_terms)[:5])}"
        )
    for config_id, frame in predictions_by_config.items():
        for column in ("uniprot_id", "go_id", "score", "split"):
            if column not in frame.columns:
                raise ValueError(f"{config_id}/{namespace}: predictions have no '{column}' column")
        proteins = set(frame["uniprot_id"].astype(str))
        if proteins != set(split_map):
            raise ValueError(f"{config_id}/{namespace}: protein set differs from the common set")
        if set(frame["go_id"].astype(str)) != term_set:
            raise ValueError(f"{config_id}/{namespace}: GO term set differs from the fixed set")
        if frame.duplicated(["uniprot_id", "go_id"]).any():
            raise ValueError(f"{config_id}/{namespace}: duplicate (uniprot_id, go_id) pairs")
        scores = frame["score"].to_numpy(dtype=float)
        if not np.isfinite(scores).all() or (len(scores) and (scores.min() < 0 or scores.max() > 1)):
            raise ValueError(f"{config_id}/{namespace}: scores outside [0, 1] or not finite")
        for split in SPLITS:
            got = set(frame.loc[frame["split"].astype(str) == split, "uniprot_id"].astype(str))
            if got != expected[split]:
                raise ValueError(f"{config_id}/{namespace}: '{split}' protein set differs")
    return {
        "namespace": namespace,
        "n_proteins": len(split_map),
        "n_terms": len(term_set),
        "n_test": len(expected["test"]),
        "n_val": len(expected["val"]),
    }

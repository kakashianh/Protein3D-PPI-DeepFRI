"""Load the PPD-11 embeddings and the PPD-9 splits + GO labels into arrays."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

NAMESPACES = ("MF", "BP", "CC")
SPLITS = ("train", "val", "test")
TRAIN_SPLITS = ("train", "val")


def namespace_from_model(model_name: str) -> str:
    """``DeepFRI-GCN-MF`` -> ``MF``."""

    return str(model_name).rsplit("-", 1)[-1].upper()


def _read_parquet(path: Path, columns: list[str] | None = None):
    path = Path(path)
    if path.is_dir():
        return pq.ParquetDataset(path).read(columns=columns).to_pandas()
    return pq.read_table(path, columns=columns).to_pandas()


def _columns(path: Path, wanted: list[str], optional: tuple[str, ...] = ()) -> list[str]:
    """Columns to read: ``wanted`` plus the optional ones the file has."""

    path = Path(path)
    schema = pq.ParquetDataset(path).schema if path.is_dir() else pq.read_schema(path)
    return wanted + [name for name in optional if name in schema.names]


def load_embeddings(path: Path, namespace: str) -> tuple[list[str], np.ndarray]:
    """Return ``(uniprot_ids, matrix)`` of one namespace, sorted by UniProt ID."""

    namespace = namespace.upper()
    frame = _read_parquet(path, ["uniprot_id", "embedding", "model_name"])
    frame = frame[frame["model_name"].map(namespace_from_model) == namespace]
    frame = frame.sort_values("uniprot_id")
    if frame.empty:
        raise ValueError(f"no embedding found for namespace {namespace}")
    if frame["uniprot_id"].duplicated().any():
        raise ValueError(f"namespace {namespace} has duplicate uniprot_id values")
    matrix = np.stack([np.asarray(vector, dtype=np.float32).ravel() for vector in frame["embedding"]])
    if not np.isfinite(matrix).all():
        raise ValueError(f"embedding of namespace {namespace} has non-finite values")
    return [str(value) for value in frame["uniprot_id"]], matrix


def split_mapping(frame) -> dict[str, str]:
    """Map uniprot_id -> split; stop on a duplicate or a protein in two splits."""

    splits: dict[str, str] = {}
    overlap = set()
    for uniprot_id, split in zip(frame["uniprot_id"], frame["split"]):
        uniprot_id, split = str(uniprot_id), str(split)
        if split not in SPLITS:
            raise ValueError(f"unknown split {split!r} for {uniprot_id}")
        other = splits.setdefault(uniprot_id, split)
        if other != split:
            overlap.add(uniprot_id)
    if overlap:
        raise ValueError(f"proteins in more than one split: {', '.join(sorted(overlap)[:5])}")
    return splits


def load_splits(path: Path) -> dict[str, str]:
    """Map uniprot_id -> split (``train``, ``val`` or ``test``)."""

    return split_mapping(_read_parquet(path, ["uniprot_id", "split"]))


def load_go_labels(path: Path, namespace: str) -> dict[str, set[str]]:
    """Map uniprot_id -> set of positive GO terms of one namespace."""

    columns = _columns(path, ["uniprot_id", "go_id", "namespace"], optional=("is_negative",))
    frame = _read_parquet(path, columns)
    frame = frame[frame["namespace"].astype(str).str.upper() == namespace.upper()]
    if "is_negative" in frame.columns:
        frame = frame[~frame["is_negative"].eq(True)]
    labels: dict[str, set[str]] = {}
    for row in frame.itertuples(index=False):
        labels.setdefault(str(row.uniprot_id), set()).add(str(row.go_id))
    return labels


@dataclass
class NamespaceDataset:
    """Label matrix of one namespace: rows are proteins, columns are GO terms."""

    namespace: str
    uniprot_ids: list[str]
    splits: np.ndarray
    X: np.ndarray
    y: np.ndarray
    terms: list[str]
    min_positives: int = 3

    @property
    def dim(self) -> int:
        return int(self.X.shape[1])

    def mask(self, split: str) -> np.ndarray:
        return self.splits == split

    def encoder(self) -> dict:
        return {
            "namespace": self.namespace,
            "dim": self.dim,
            "min_positives": self.min_positives,
            "terms": {term: index for index, term in enumerate(self.terms)},
        }


def build_dataset(
    embeddings_path: Path,
    splits_path: Path,
    labels_path: Path,
    namespace: str,
    min_positives: int = 3,
    allowed_splits: tuple[str, ...] = TRAIN_SPLITS,
) -> NamespaceDataset:
    """Build the dataset of one namespace from ``allowed_splits`` only.

    Terms with fewer than ``min_positives`` positives in the train split are
    dropped. A protein without positive labels gets an all-zero row.
    """

    namespace = namespace.upper()
    unknown = set(allowed_splits) - set(SPLITS)
    if unknown:
        raise ValueError(f"unknown split name: {', '.join(sorted(unknown))}")
    splits = load_splits(splits_path)
    ids, matrix = load_embeddings(embeddings_path, namespace)
    labels = load_go_labels(labels_path, namespace)

    keep = [index for index, uniprot_id in enumerate(ids) if splits.get(uniprot_id) in allowed_splits]
    ids = [ids[index] for index in keep]
    matrix = matrix[keep]
    split_array = np.array([splits[uniprot_id] for uniprot_id in ids])

    train_mask = split_array == "train"
    term_counts: dict[str, int] = {}
    for uniprot_id, is_train in zip(ids, train_mask):
        if not is_train:
            continue
        for term in labels.get(uniprot_id, set()):
            term_counts[term] = term_counts.get(term, 0) + 1
    if min_positives < 1:
        raise ValueError(f"min_positives must be at least 1, got {min_positives}")
    terms = sorted(term for term, count in term_counts.items() if count >= min_positives)
    term_index = {term: index for index, term in enumerate(terms)}

    y = np.zeros((len(ids), len(terms)), dtype=np.float32)
    for row, uniprot_id in enumerate(ids):
        for term in labels.get(uniprot_id, set()):
            column = term_index.get(term)
            if column is not None:
                y[row, column] = 1.0
    return NamespaceDataset(
        namespace=namespace,
        uniprot_ids=ids,
        splits=split_array,
        X=matrix.astype(np.float32),
        y=y,
        terms=terms,
        min_positives=min_positives,
    )


def save_label_encoder(path: Path, dataset: NamespaceDataset) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(dataset.encoder(), indent=2, sort_keys=True), encoding="utf-8")


def load_label_encoder(path: Path) -> list[str]:
    """GO terms in column order, read from ``label_encoder.json``."""

    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    return [term for term, _ in sorted(payload["terms"].items(), key=lambda item: item[1])]

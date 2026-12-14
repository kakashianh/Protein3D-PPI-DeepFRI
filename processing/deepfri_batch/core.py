"""PPD-11: helpers for the Spark batch job.

Nothing here imports TensorFlow or Spark, so the helpers stay testable on a
plain Python environment. Model loading lives in ``deepfri_batch.udf``.
"""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Iterable, Mapping, Sequence

import pandas as pd

from deepfri_infer.core import DEFAULT_CMAP_THRESHOLD, DEFAULT_MAX_LENGTH, DEFAULT_TOP_K
from deepfri_infer.job import DEFAULT_DATASET_VERSION, DEFAULT_INFERENCE_VERSION

DEFAULT_BASE_VERSION = "deepfri-gcn-cpu-0.1"
DEFAULT_NAMESPACES = ("MF", "BP", "CC")
DEFAULT_BATCH_SIZE = 16
DEFAULT_PARTITIONS = 4

INPUT_COLUMNS = [
    "uniprot_id",
    "structure_source",
    "split",
    "dataset_version",
    "inference_version",
    "contact_map_path",
    "residues_path",
]

STATUS_COLUMNS = [
    "uniprot_id",
    "namespace",
    "status",
    "embedding_dim",
    "length",
    "truncated",
    "error_type",
    "message",
]

STATUS_SCHEMA = (
    "uniprot_id string, namespace string, status string, embedding_dim int, "
    "length int, truncated boolean, error_type string, message string"
)


def inference_version(
    models_dir: Path,
    base: str = DEFAULT_INFERENCE_VERSION,
    model_config: str = "model_config.json",
) -> str:
    """Hash the weight set so a changed model gives a new ``inference_version``.

    Hashing 1.3 GB of HDF5 on every run is too slow, so the name and size of
    each weight file are hashed, together with the full model config.
    """

    models_dir = Path(models_dir)
    digest = hashlib.sha256()
    config_path = models_dir / model_config
    if config_path.is_file():
        digest.update(config_path.read_bytes())
    for pattern in ("*_model_params.json", "*.hdf5"):
        for path in sorted(models_dir.glob(pattern)):
            digest.update(f"{path.name}:{path.stat().st_size};".encode("utf-8"))
    return f"{base}+{digest.hexdigest()[:8]}"


def load_structure_sources(residues_dir: Path, ids: Sequence[str]) -> dict[str, str]:
    """Return ``uniprot_id -> pdb|alphafold`` from the residue hive partitions."""

    import pyarrow.dataset as ds

    dataset = ds.dataset(str(residues_dir), format="parquet", partitioning="hive")
    table = dataset.to_table(
        columns=["uniprot_id", "source"],
        filter=ds.field("uniprot_id").isin(list(ids)),
    )
    frame = table.to_pandas()
    frame = frame[frame["uniprot_id"].isin(set(ids))].drop_duplicates("uniprot_id")
    return {str(row.uniprot_id): str(row.source) for row in frame.itertuples()}


def load_splits(splits_path: Path, dataset_version: str) -> dict[str, str]:
    """Return ``uniprot_id -> split`` for one dataset version."""

    frame = pd.read_parquet(Path(splits_path))
    frame = frame[frame["dataset_version"] == dataset_version]
    return {str(row.uniprot_id): str(row.split) for row in frame.itertuples()}


def build_input_frame(
    ids: Iterable[str],
    sources: Mapping[str, str],
    splits: Mapping[str, str],
    contact_maps_dir: Path,
    residues_dir: Path,
    dataset_version: str,
    version: str,
) -> pd.DataFrame:
    """Return the rows that Spark spreads over its partitions."""

    contact_maps_dir = Path(contact_maps_dir)
    rows = [
        {
            "uniprot_id": uniprot_id,
            "structure_source": sources.get(uniprot_id),
            "split": splits.get(uniprot_id),
            "dataset_version": dataset_version,
            "inference_version": version,
            "contact_map_path": str(contact_maps_dir / f"{uniprot_id}.npy"),
            "residues_path": str(residues_dir),
        }
        for uniprot_id in sorted(set(ids))
    ]
    return pd.DataFrame(rows, columns=INPUT_COLUMNS)


def done_ids(output: Path, version: str) -> set[str]:
    """Return the proteins that already have an embedding for ``version``."""

    import pyarrow.dataset as ds

    embeddings = Path(output) / "embeddings"
    if not embeddings.exists():
        return set()
    try:
        dataset = ds.dataset(str(embeddings), format="parquet")
    except Exception:  # noqa: BLE001 - an empty or broken cache must not stop the job
        return set()
    names = set(dataset.schema.names)
    if not {"uniprot_id", "inference_version"} <= names:
        return set()
    table = dataset.to_table(columns=["uniprot_id", "inference_version"])
    frame = table.to_pandas()
    frame = frame[frame["inference_version"] == version]
    return {str(value) for value in frame["uniprot_id"].unique()}


def chunk_frame(frame: pd.DataFrame, size: int) -> list[pd.DataFrame]:
    """Split a pandas frame into chunks of at most ``size`` rows."""

    if size <= 0 or len(frame) <= size:
        return [frame]
    return [frame.iloc[start : start + size] for start in range(0, len(frame), size)]


__all__ = [
    "DEFAULT_BASE_VERSION",
    "DEFAULT_BATCH_SIZE",
    "DEFAULT_DATASET_VERSION",
    "DEFAULT_NAMESPACES",
    "DEFAULT_CMAP_THRESHOLD",
    "DEFAULT_MAX_LENGTH",
    "DEFAULT_PARTITIONS",
    "DEFAULT_TOP_K",
    "INPUT_COLUMNS",
    "STATUS_COLUMNS",
    "STATUS_SCHEMA",
    "build_input_frame",
    "chunk_frame",
    "done_ids",
    "inference_version",
    "load_splits",
    "load_structure_sources",
]

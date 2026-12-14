"""PPD-11: run DeepFRI inside a Spark partition.

The Spark task calls ``map_partition`` through ``mapInPandas``. One worker
process keeps its ``DeepFRIPredictor`` objects in ``_MODEL_CACHE``, so a model
is loaded once per executor, not once per protein batch.
"""

from __future__ import annotations

import uuid
from pathlib import Path
from typing import Callable, Iterable, Iterator, Mapping, Sequence

import numpy as np
import pandas as pd

from deepfri_infer.core import (
    EMBEDDING_COLUMNS,
    ERROR_COLUMNS,
    PREDICTION_COLUMNS,
    crop_pair,
    load_contact_map,
    sequence_from_residues,
    top_go_terms,
)

from .core import STATUS_COLUMNS, chunk_frame

RESIDUE_COLUMNS = ("uniprot_id", "residue_index", "residue_one_letter", "is_missing_ca")

_MODEL_CACHE: dict[tuple[str, str], object] = {}


def _default_factory(models_dir: Path, namespace: str):
    from deepfri_infer.predictor import DeepFRIPredictor

    return DeepFRIPredictor(models_dir=models_dir, ontology=namespace)


def get_predictor(models_dir, namespace: str, factory: Callable | None = None):
    """Return the cached predictor for one ontology, loading it once per worker."""

    key = (str(models_dir), namespace.lower())
    if key not in _MODEL_CACHE:
        _MODEL_CACHE[key] = (factory or _default_factory)(Path(models_dir), namespace)
    return _MODEL_CACHE[key]


def clear_model_cache() -> None:
    """Drop the cached models, for tests."""

    _MODEL_CACHE.clear()


def read_residue_sequences(residues_path, ids: Sequence[str]) -> dict[str, str]:
    """Build ``uniprot_id -> sequence`` from the residue table for ``ids``."""

    import pyarrow.dataset as ds

    dataset = ds.dataset(str(residues_path), format="parquet")
    table = dataset.to_table(
        columns=list(RESIDUE_COLUMNS),
        filter=ds.field("uniprot_id").isin(list(ids)),
    )
    frame = table.to_pandas()
    sequences = {}
    for uniprot_id, group in frame.groupby("uniprot_id", sort=False):
        sequence = sequence_from_residues(group)
        if sequence:
            sequences[str(uniprot_id)] = sequence
    return sequences


def predict_batch(
    frame: pd.DataFrame,
    settings: Mapping,
    predictor_factory: Callable | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Run one batch of proteins and return ``(embeddings, predictions, errors)``.

    A failure on one protein becomes an error row; the other proteins in the
    batch still run.
    """

    namespaces: Sequence[str] = tuple(settings["namespaces"])
    models_dir = Path(settings["models_dir"])
    embeddings: list[dict] = []
    predictions: list[dict] = []
    errors: list[dict] = []

    sequences = read_residue_sequences(settings["residues_path"], frame["uniprot_id"])
    for row in frame.itertuples(index=False):
        uniprot_id = str(row.uniprot_id)
        sequence = sequences.get(uniprot_id)
        if not sequence:
            errors.append(
                {
                    "uniprot_id": uniprot_id,
                    "error_type": "empty_sequence",
                    "message": "no residue with a one-letter code",
                }
            )
            continue
        try:
            matrix = load_contact_map(Path(row.contact_map_path))
        except FileNotFoundError:
            errors.append(
                {
                    "uniprot_id": uniprot_id,
                    "error_type": "missing_contact_map",
                    "message": f"{Path(row.contact_map_path).name} not found",
                }
            )
            continue
        except Exception as exc:  # noqa: BLE001 - reported per protein
            errors.append(
                {
                    "uniprot_id": uniprot_id,
                    "error_type": "bad_contact_map",
                    "message": str(exc),
                }
            )
            continue
        if matrix.shape[0] != len(sequence):
            errors.append(
                {
                    "uniprot_id": uniprot_id,
                    "error_type": "length_mismatch",
                    "message": f"sequence {len(sequence)} vs contact map {matrix.shape[0]}",
                }
            )
            continue

        cropped, matrix = crop_pair(sequence, matrix, int(settings["max_length"]))
        truncated = len(cropped) < len(sequence)
        for namespace in namespaces:
            try:
                model = get_predictor(models_dir, namespace, predictor_factory)
                result = model.predict(cropped, matrix)
            except Exception as exc:  # noqa: BLE001 - one protein must not stop the batch
                errors.append(
                    {
                        "uniprot_id": uniprot_id,
                        "error_type": f"predict_error_{namespace.lower()}",
                        "message": str(exc),
                    }
                )
                continue

            vector = np.asarray(result["embedding"], dtype=np.float32).reshape(-1)
            if not np.all(np.isfinite(vector)):
                errors.append(
                    {
                        "uniprot_id": uniprot_id,
                        "error_type": f"bad_embedding_{namespace.lower()}",
                        "message": "embedding has NaN or inf values",
                    }
                )
                continue

            model_name = result.get("model_name", f"DeepFRI-GCN-{namespace}")
            embeddings.append(
                {
                    "uniprot_id": uniprot_id,
                    "model_name": model_name,
                    "embedding": vector.tolist(),
                    "structure_source": row.structure_source,
                    "length": len(cropped),
                    "truncated": truncated,
                    "split": row.split,
                    "dataset_version": row.dataset_version,
                    "inference_version": row.inference_version,
                }
            )
            rankings = _rank_terms(result, model, settings)
            for item in rankings:
                predictions.append(
                    {
                        "uniprot_id": uniprot_id,
                        "namespace": namespace,
                        "go_id": item["go_id"],
                        "go_name": item["go_name"],
                        "score": item["score"],
                        "model_name": model_name,
                        "split": row.split,
                        "dataset_version": row.dataset_version,
                        "inference_version": row.inference_version,
                    }
                )

    return (
        pd.DataFrame(embeddings, columns=EMBEDDING_COLUMNS),
        pd.DataFrame(predictions, columns=PREDICTION_COLUMNS),
        pd.DataFrame(errors, columns=ERROR_COLUMNS),
    )


def _rank_terms(result: Mapping, model, settings: Mapping) -> list[dict]:
    """Return the top GO terms of one prediction."""

    scores = result["go_scores"]
    goterms = getattr(model, "goterms", None)
    gonames = getattr(model, "gonames", None)
    top_k = int(settings["top_k"])
    if goterms is not None and len(goterms):
        vector = np.array([scores.get(str(term), 0.0) for term in goterms])
        return top_go_terms(vector, goterms, gonames, top_k)
    ranked = [{"go_id": key, "go_name": "", "score": value} for key, value in scores.items()]
    ranked.sort(key=lambda item: item["score"], reverse=True)
    return ranked[:top_k]


def _status_rows(
    frame: pd.DataFrame,
    embeddings: pd.DataFrame,
    errors: pd.DataFrame,
) -> list[dict]:
    """Summarise one batch for the driver, one row per protein."""

    rows = []
    for uniprot_id in frame["uniprot_id"]:
        uniprot_id = str(uniprot_id)
        errors_for = errors[errors["uniprot_id"] == uniprot_id]
        if len(errors_for):
            for error in errors_for.itertuples(index=False):
                rows.append(
                    {
                        "uniprot_id": uniprot_id,
                        "namespace": "",
                        "status": "error",
                        "embedding_dim": 0,
                        "length": 0,
                        "truncated": False,
                        "error_type": str(error.error_type),
                        "message": str(error.message),
                    }
                )
        own = embeddings[embeddings["uniprot_id"] == uniprot_id]
        if own.empty:
            continue
        for row in own.itertuples(index=False):
            rows.append(
                {
                    "uniprot_id": uniprot_id,
                    "namespace": str(getattr(row, "model_name", "")),
                    "status": "ok",
                    "embedding_dim": len(row.embedding),
                    "length": int(row.length),
                    "truncated": bool(row.truncated),
                    "error_type": "",
                    "message": "",
                }
            )
    return rows


def _write_part(directory: Path, frame: pd.DataFrame, suffix: str) -> None:
    """Write one Parquet part; the part name is unique per task attempt.

    ``model_name`` lives in the directory name (``model_name=...``), so it is
    dropped from the file to keep the Hive partition column unambiguous.
    """

    import pyarrow as pa
    import pyarrow.parquet as pq

    if directory.name.startswith("model_name="):
        frame = frame.drop(columns=["model_name"], errors="ignore")
    directory.mkdir(parents=True, exist_ok=True)
    name = f"part-{suffix}-{uuid.uuid4().hex}.parquet"
    pq.write_table(pa.Table.from_pandas(frame, preserve_index=False), directory / name)


def map_partition(
    batches: Iterable[pd.DataFrame],
    settings: Mapping,
    output: str | Path,
    predictor_factory: Callable | None = None,
) -> Iterator[pd.DataFrame]:
    """``mapInPandas`` body: predict the proteins of one Spark partition."""

    status: list[dict] = []
    for frame in batches:
        if frame.empty:
            continue
        for chunk in chunk_frame(frame[list(frame.columns)], int(settings.get("batch_size", 16))):
            embeddings, predictions, errors = predict_batch(
                chunk, settings, predictor_factory
            )
            if len(embeddings):
                for model_name, part in embeddings.groupby("model_name", sort=False):
                    _write_part(
                        Path(output) / "embeddings" / f"model_name={model_name}",
                        part,
                        f"{settings['run_tag']}",
                    )
            if len(predictions):
                for model_name, part in predictions.groupby("model_name", sort=False):
                    _write_part(
                        Path(output) / "go_predictions" / f"model_name={model_name}",
                        part,
                        f"{settings['run_tag']}",
                    )
            status.extend(_status_rows(chunk, embeddings, errors))
    yield pd.DataFrame(status, columns=STATUS_COLUMNS)


__all__ = [
    "clear_model_cache",
    "get_predictor",
    "map_partition",
    "predict_batch",
    "read_residue_sequences",
]

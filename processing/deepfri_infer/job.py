"""PPD-10: run DeepFRI inference on the demo protein set.

Reads the PPD-7 ``residues`` table, the PPD-8 contact maps and the PPD-9
``splits`` table, calls the pretrained DeepFRI GCN models and writes the
``embeddings`` and ``go_predictions`` tables.
"""

from __future__ import annotations

import json
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterable, Mapping, Sequence

import numpy as np
import pandas as pd

from .core import (
    DEFAULT_CMAP_THRESHOLD,
    DEFAULT_MAX_LENGTH,
    DEFAULT_NAMESPACES,
    DEFAULT_TOP_K,
    EMBEDDING_COLUMNS,
    ERROR_COLUMNS,
    PREDICTION_COLUMNS,
    check_pair,
    crop_pair,
    load_contact_map,
    read_ids,
    sequence_from_residues,
    top_go_terms,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DATA_ROOT = REPO_ROOT / "ingestion" / "data"
DEFAULT_MODELS_DIR = REPO_ROOT / "models" / "deepfri" / "trained_models"
DEFAULT_DATASET_VERSION = "v1.0-demo100"
DEFAULT_INFERENCE_VERSION = "deepfri-gcn-cpu-0.1"


@dataclass
class JobSettings:
    data_root: Path = DEFAULT_DATA_ROOT
    output: Path | None = None
    residues_dir: Path | None = None
    contact_maps_dir: Path | None = None
    splits_path: Path | None = None
    models_dir: Path = DEFAULT_MODELS_DIR
    id_file: Path | None = None
    dataset_version: str = DEFAULT_DATASET_VERSION
    namespaces: Sequence[str] = DEFAULT_NAMESPACES
    top_k: int = DEFAULT_TOP_K
    max_length: int = DEFAULT_MAX_LENGTH
    cmap_threshold: float = DEFAULT_CMAP_THRESHOLD
    inference_version: str = DEFAULT_INFERENCE_VERSION
    limit: int | None = None
    dry_run: bool = False
    sample_output: Path | None = None
    sample_size: int = 5

    def resolved(self) -> "JobSettings":
        data_root = Path(self.data_root)
        processed = data_root / "processed"
        if self.residues_dir is None:
            self.residues_dir = processed / "residues"
        if self.contact_maps_dir is None:
            self.contact_maps_dir = processed / "contact_maps"
        if self.splits_path is None:
            self.splits_path = processed / "splits" / "splits.parquet"
        if self.output is None:
            self.output = processed / "deepfri"
        return self


def load_residue_sequences(residues_dir: Path, ids: Iterable[str]) -> dict[str, str]:
    """Return ``uniprot_id -> sequence`` in contact-map order."""

    wanted = set(ids)
    frame = pd.read_parquet(Path(residues_dir), columns=[
        "uniprot_id",
        "residue_index",
        "residue_one_letter",
        "is_missing_ca",
    ])
    frame = frame[frame["uniprot_id"].isin(wanted)]
    sequences = {}
    for uniprot_id, group in frame.groupby("uniprot_id", sort=False):
        sequence = sequence_from_residues(group)
        if sequence:
            sequences[str(uniprot_id)] = sequence
    return sequences


def load_structure_sources(residues_dir: Path, ids: Iterable[str]) -> dict[str, str]:
    """Return ``uniprot_id -> pdb|alphafold`` from the hive partitions."""

    wanted = set(ids)
    frame = pd.read_parquet(Path(residues_dir), columns=["uniprot_id", "source"])
    frame = frame[frame["uniprot_id"].isin(wanted)].drop_duplicates("uniprot_id")
    return {str(row.uniprot_id): str(row.source) for row in frame.itertuples()}


def load_splits(splits_path: Path, dataset_version: str) -> dict[str, str]:
    """Return ``uniprot_id -> split`` for one dataset version."""

    frame = pd.read_parquet(Path(splits_path))
    frame = frame[frame["dataset_version"] == dataset_version]
    return {str(row.uniprot_id): str(row.split) for row in frame.itertuples()}


def validate_inputs(
    sequences: Mapping[str, str],
    contact_maps_dir: Path,
    max_length: int,
) -> tuple[list[dict], list[dict]]:
    """Return ``(ready, errors)`` after checking every pair."""

    ready, errors = [], []
    for uniprot_id, sequence in sequences.items():
        path = Path(contact_maps_dir) / f"{uniprot_id}.npy"
        if not path.exists():
            errors.append(
                {
                    "uniprot_id": uniprot_id,
                    "error_type": "missing_contact_map",
                    "message": f"{path.name} not found",
                }
            )
            continue
        try:
            matrix = load_contact_map(path)
        except Exception as exc:  # noqa: BLE001 - reported per protein
            errors.append(
                {
                    "uniprot_id": uniprot_id,
                    "error_type": "bad_contact_map",
                    "message": str(exc),
                }
            )
            continue
        info = check_pair(sequence, matrix)
        if not info["length_match"]:
            errors.append(
                {
                    "uniprot_id": uniprot_id,
                    "error_type": "length_mismatch",
                    "message": (
                        f"sequence {info['sequence_length']} vs "
                        f"contact map {info['contact_map_size']}"
                    ),
                }
            )
            continue
        info["uniprot_id"] = uniprot_id
        info["truncated"] = bool(max_length > 0 and info["sequence_length"] > max_length)
        ready.append(info)
    return ready, errors


def _predictor_factory(models_dir: Path, namespace: str) -> Callable:
    from .predictor import DeepFRIPredictor

    return DeepFRIPredictor(models_dir=models_dir, ontology=namespace)


def run(
    settings: JobSettings,
    predictor_factory: Callable[[Path, str], object] | None = None,
) -> dict:
    """Run the job and return a summary dictionary."""

    settings = settings.resolved()
    factory = predictor_factory or _predictor_factory
    timings: dict[str, float] = {}

    start = time.perf_counter()
    if settings.id_file is not None:
        ids = read_ids(settings.id_file)
    else:
        ids = sorted(path.stem for path in Path(settings.contact_maps_dir).glob("*.npy"))
    if settings.limit is not None:
        ids = ids[: settings.limit]
    timings["read_ids_seconds"] = round(time.perf_counter() - start, 3)

    start = time.perf_counter()
    sequences = load_residue_sequences(settings.residues_dir, ids)
    sources = load_structure_sources(settings.residues_dir, ids)
    splits = load_splits(settings.splits_path, settings.dataset_version)
    timings["load_inputs_seconds"] = round(time.perf_counter() - start, 3)

    ready, errors = validate_inputs(sequences, settings.contact_maps_dir, settings.max_length)
    summary = {
        "proteins_requested": len(ids),
        "proteins_with_sequence": len(sequences),
        "proteins_ready": len(ready),
        "proteins_failed": len(errors),
        "dataset_version": settings.dataset_version,
        "namespaces": list(settings.namespaces),
        "contact_map_threshold": settings.cmap_threshold,
        "max_length": settings.max_length,
        "dry_run": settings.dry_run,
    }
    if settings.dry_run:
        summary["errors"] = errors
        summary["timings_seconds"] = timings
        summary["split_sizes"] = _split_sizes(ready, splits)
        return summary

    Path(settings.output).mkdir(parents=True, exist_ok=True)
    embeddings: list[dict] = []
    predictions: list[dict] = []
    model_versions: dict[str, dict] = {}

    for namespace in settings.namespaces:
        start = time.perf_counter()
        model = factory(settings.models_dir, namespace)
        timings[f"load_model_{namespace.lower()}_seconds"] = round(time.perf_counter() - start, 3)

        namespace_start = time.perf_counter()
        for info in ready:
            uniprot_id = info["uniprot_id"]
            sequence = sequences[uniprot_id]
            matrix = load_contact_map(Path(settings.contact_maps_dir) / f"{uniprot_id}.npy")
            row, matrix = crop_pair(sequence, matrix, settings.max_length)
            try:
                result = model.predict(row, matrix)
            except Exception as exc:  # noqa: BLE001 - one protein must not stop the batch
                errors.append(
                    {
                        "uniprot_id": uniprot_id,
                        "error_type": f"predict_error_{namespace.lower()}",
                        "message": str(exc),
                    }
                )
                continue

            split = splits.get(uniprot_id)
            embeddings.append(
                {
                    "uniprot_id": uniprot_id,
                    "model_name": result.get("model_name", f"DeepFRI-GCN-{namespace}"),
                    "embedding": np.asarray(result["embedding"], dtype=np.float32).tolist(),
                    "structure_source": sources.get(uniprot_id),
                    "length": len(row),
                    "truncated": info["truncated"],
                    "split": split,
                    "dataset_version": settings.dataset_version,
                    "inference_version": settings.inference_version,
                }
            )
            goterms = getattr(model, "goterms", [])
            gonames = getattr(model, "gonames", [])
            scores = result["go_scores"]
            if goterms is not None and len(goterms):
                score_vector = np.array([scores.get(str(term), 0.0) for term in goterms])
                ranked = top_go_terms(score_vector, goterms, gonames, settings.top_k)
            else:
                ranked = [{"go_id": k, "go_name": "", "score": v} for k, v in scores.items()]
                ranked.sort(key=lambda item: item["score"], reverse=True)
                ranked = ranked[: settings.top_k]
            for item in ranked:
                predictions.append(
                    {
                        "uniprot_id": uniprot_id,
                        "namespace": namespace,
                        "go_id": item["go_id"],
                        "go_name": item["go_name"],
                        "score": item["score"],
                        "model_name": result.get("model_name", f"DeepFRI-GCN-{namespace}"),
                        "split": split,
                        "dataset_version": settings.dataset_version,
                        "inference_version": settings.inference_version,
                    }
                )
            model_versions[namespace] = {
                "model_name": result.get("model_name", f"DeepFRI-GCN-{namespace}"),
                "embedding_dim": int(result.get("embedding_dim", 0)),
                "tensorflow_version": result.get("tensorflow_version"),
            }
        timings[f"predict_{namespace.lower()}_seconds"] = round(
            time.perf_counter() - namespace_start, 3
        )

    start = time.perf_counter()
    embedding_frame = pd.DataFrame(embeddings, columns=EMBEDDING_COLUMNS)
    prediction_frame = pd.DataFrame(predictions, columns=PREDICTION_COLUMNS)
    error_frame = pd.DataFrame(errors, columns=ERROR_COLUMNS)
    embedding_path = Path(settings.output) / "embeddings.parquet"
    prediction_path = Path(settings.output) / "go_predictions.parquet"
    error_path = Path(settings.output) / "inference_errors.parquet"
    embedding_frame.to_parquet(embedding_path, index=False)
    prediction_frame.to_parquet(prediction_path, index=False)
    error_frame.to_parquet(error_path, index=False)
    if settings.sample_output is not None:
        write_samples(
            settings.sample_output,
            embedding_frame,
            prediction_frame,
            settings.top_k,
            settings.sample_size,
        )
    timings["write_seconds"] = round(time.perf_counter() - start, 3)

    timings["total_seconds"] = round(sum(
        value for key, value in timings.items() if key != "total_seconds"
    ), 3)

    summary.update(
        {
            "proteins_failed": len(errors),
            "embeddings": len(embedding_frame),
            "go_predictions": len(prediction_frame),
            "models": model_versions,
            "timings_seconds": timings,
            "split_sizes": _split_sizes(ready, splits),
            "paths": {
                "embeddings": str(embedding_path),
                "go_predictions": str(prediction_path),
                "inference_errors": str(error_path),
            },
        }
    )
    with (Path(settings.output) / "metadata.json").open("w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2, sort_keys=True)
        handle.write("\n")
    return summary


def _split_sizes(ready: Sequence[Mapping], splits: Mapping[str, str]) -> dict[str, int]:
    sizes: dict[str, int] = {}
    for info in ready:
        name = splits.get(info["uniprot_id"], "unassigned")
        sizes[name] = sizes.get(name, 0) + 1
    return sizes


def write_samples(
    path: Path,
    embedding_frame: pd.DataFrame,
    prediction_frame: pd.DataFrame,
    top_k: int,
    sample_size: int,
) -> None:
    """Write a small JSON file with the first proteins, for the smoke test."""

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    sample_ids = list(dict.fromkeys(embedding_frame["uniprot_id"]))[:sample_size]
    proteins = []
    for uniprot_id in sample_ids:
        rows = prediction_frame[prediction_frame["uniprot_id"] == uniprot_id]
        embeddings = embedding_frame[embedding_frame["uniprot_id"] == uniprot_id]
        namespaces = {}
        for namespace, group in rows.groupby("namespace"):
            namespaces[namespace] = group.head(top_k)[
                ["go_id", "go_name", "score"]
            ].to_dict(orient="records")
        proteins.append(
            {
                "uniprot_id": uniprot_id,
                "split": rows["split"].iloc[0] if len(rows) else None,
                "structure_source": embeddings["structure_source"].iloc[0] if len(embeddings) else None,
                "length": int(embeddings["length"].iloc[0]) if len(embeddings) else None,
                "embedding_dim": len(embeddings["embedding"].iloc[0]) if len(embeddings) else 0,
                "top_go": namespaces,
            }
        )
    with path.open("w", encoding="utf-8") as handle:
        json.dump({"top_k": top_k, "proteins": proteins}, handle, indent=2, sort_keys=True)
        handle.write("\n")

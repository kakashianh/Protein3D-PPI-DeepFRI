"""PPD-11: Spark job that runs DeepFRI on every protein with a contact map.

Spark spreads the protein IDs over partitions and each partition calls
``deepfri_infer`` inside ``mapInPandas``. The workers write the ``embeddings``
and ``go_predictions`` Parquet parts themselves, so Spark's own writer is not
needed. The driver collects a small status frame, writes
``inference_errors.parquet`` and the manifest.
"""

from __future__ import annotations

import json
import os
import shutil
import sys
import time
from dataclasses import dataclass, field
from functools import partial
from pathlib import Path
from typing import Callable, Sequence

import pandas as pd

from deepfri_infer.core import DEFAULT_CMAP_THRESHOLD, DEFAULT_MAX_LENGTH, DEFAULT_TOP_K

from .core import (
    DEFAULT_BATCH_SIZE,
    DEFAULT_DATASET_VERSION,
    DEFAULT_NAMESPACES,
    DEFAULT_PARTITIONS,
    STATUS_COLUMNS,
    STATUS_SCHEMA,
    build_input_frame,
    done_ids,
    inference_version,
    load_splits,
    load_structure_sources,
)

APP_NAME = "protein3d-ppd11-deepfri-batch"
REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DATA_ROOT = REPO_ROOT / "ingestion" / "data"
DEFAULT_MODELS_DIR = REPO_ROOT / "models" / "deepfri" / "trained_models"
DEFAULT_IDS_FILE = REPO_ROOT / ".task" / "PPD-5" / "demo_ids_100.csv"

INPUT_SCHEMA = (
    "uniprot_id string, structure_source string, split string, "
    "dataset_version string, inference_version string, "
    "contact_map_path string, residues_path string"
)


@dataclass
class JobSettings:
    """Settings of one batch run. ``resolved()`` fills the derived paths."""

    data_root: Path = DEFAULT_DATA_ROOT
    output: Path | None = None
    residues_dir: Path | None = None
    contact_maps_dir: Path | None = None
    splits_path: Path | None = None
    models_dir: Path = DEFAULT_MODELS_DIR
    id_file: Path | None = DEFAULT_IDS_FILE
    dataset_version: str = DEFAULT_DATASET_VERSION
    namespaces: Sequence[str] = DEFAULT_NAMESPACES
    top_k: int = DEFAULT_TOP_K
    max_length: int = DEFAULT_MAX_LENGTH
    cmap_threshold: float = DEFAULT_CMAP_THRESHOLD
    inference_version: str | None = None
    base_version: str = "deepfri-gcn-cpu-0.1"
    batch_size: int = DEFAULT_BATCH_SIZE
    partitions: int = DEFAULT_PARTITIONS
    master: str = "local[*]"
    driver_memory: str = "2g"
    shuffle_partitions: int = 8
    limit: int | None = None
    force: bool = False
    dry_run: bool = False
    predictor_factory: Callable | None = field(default=None, repr=False)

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
            self.output = processed / "deepfri_batch"
        self.residues_dir = Path(self.residues_dir)
        self.contact_maps_dir = Path(self.contact_maps_dir)
        self.splits_path = Path(self.splits_path)
        self.output = Path(self.output)
        self.models_dir = Path(self.models_dir)
        if self.id_file is not None:
            self.id_file = Path(self.id_file)
        return self

    def prediction_settings(self, version: str, run_tag: str) -> dict:
        """Plain dict handed to the Spark workers."""

        return {
            "models_dir": str(self.models_dir),
            "residues_path": str(self.residues_dir),
            "namespaces": list(self.namespaces),
            "top_k": self.top_k,
            "max_length": self.max_length,
            "cmap_threshold": self.cmap_threshold,
            "batch_size": self.batch_size,
            "run_tag": run_tag,
        }


def build_session(settings: JobSettings):
    """Create the Spark session, with the venv Python for the workers."""

    os.environ.setdefault("PYSPARK_PYTHON", sys.executable)
    os.environ.setdefault("PYSPARK_DRIVER_PYTHON", sys.executable)
    # TensorFlow and Spark both start thread pools; keep the logs quiet.
    os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "2")

    from pyspark.sql import SparkSession

    builder = (
        SparkSession.builder.master(settings.master)
        .appName(APP_NAME)
        .config("spark.sql.shuffle.partitions", str(settings.shuffle_partitions))
        .config("spark.driver.memory", settings.driver_memory)
        .config("spark.pyspark.python", sys.executable)
        .config("spark.sql.execution.arrow.pyspark.enabled", "true")
        .config("spark.python.worker.reuse", "true")
    )
    if settings.master.startswith("local"):
        builder = builder.config("spark.ui.enabled", "false")
    spark = builder.getOrCreate()
    spark.sparkContext.setLogLevel("ERROR")
    return spark


def read_ids(path: Path) -> list[str]:
    """Read one UniProt ID per line, skipping a ``uniprot_id`` header."""

    ids = []
    with Path(path).open("r", encoding="utf-8") as handle:
        for line in handle:
            value = line.strip()
            if not value or value.lower() == "uniprot_id":
                continue
            ids.append(value.split(",")[0].strip())
    return ids


def _requested_ids(settings: JobSettings) -> list[str]:
    if settings.id_file is not None and Path(settings.id_file).exists():
        ids = read_ids(settings.id_file)
    else:
        ids = sorted(path.stem for path in Path(settings.contact_maps_dir).glob("*.npy"))
    if settings.limit is not None:
        ids = ids[: settings.limit]
    return ids


def run(
    settings: JobSettings,
    spark=None,
    predictor_factory: Callable | None = None,
) -> dict:
    """Run the batch job and return a summary dictionary."""

    settings = settings.resolved()
    factory = predictor_factory or settings.predictor_factory
    started = time.perf_counter()
    timings: dict[str, float] = {}

    version = settings.inference_version or inference_version(
        settings.models_dir, base=settings.base_version
    )
    ids = _requested_ids(settings)

    step = time.perf_counter()
    sources = load_structure_sources(settings.residues_dir, ids)
    splits = load_splits(settings.splits_path, settings.dataset_version)
    timings["load_inputs_seconds"] = round(time.perf_counter() - step, 3)

    missing = sorted(set(ids) - set(sources))
    requested = [uniprot_id for uniprot_id in ids if uniprot_id in sources]
    cached: set[str] = set() if settings.force else done_ids(settings.output, version)
    pending = [uniprot_id for uniprot_id in requested if uniprot_id not in cached]

    input_frame = build_input_frame(
        pending,
        sources,
        splits,
        settings.contact_maps_dir,
        settings.residues_dir,
        settings.dataset_version,
        version,
    )
    summary = {
        "proteins_requested": len(ids),
        "proteins_missing_sequence": len(missing),
        "proteins_pending": len(pending),
        "proteins_cached": len(requested) - len(pending),
        "dataset_version": settings.dataset_version,
        "inference_version": version,
        "namespaces": list(settings.namespaces),
        "master": settings.master,
        "partitions": settings.partitions,
        "batch_size": settings.batch_size,
        "output": str(settings.output),
    }
    if settings.dry_run:
        summary["missing_ids"] = missing
        summary["timings_seconds"] = timings
        return summary

    output = Path(settings.output)
    if settings.force:
        for name in ("embeddings", "go_predictions"):
            shutil.rmtree(output / name, ignore_errors=True)
    output.mkdir(parents=True, exist_ok=True)

    status = pd.DataFrame(columns=STATUS_COLUMNS)
    own_session = spark is None
    if pending:
        step = time.perf_counter()
        spark = spark or build_session(settings)
        timings["session_seconds"] = round(time.perf_counter() - step, 3)

        run_tag = f"{int(time.time())}"
        work = spark.createDataFrame(input_frame, schema=INPUT_SCHEMA)
        work = work.repartition(max(1, min(settings.partitions, len(pending))))

        body = partial(
            _map_partition,
            settings=settings.prediction_settings(version, run_tag),
            output=str(output),
            predictor_factory=factory,
        )
        step = time.perf_counter()
        statuses = work.mapInPandas(body, schema=STATUS_SCHEMA)
        status = statuses.toPandas()
        timings["inference_seconds"] = round(time.perf_counter() - step, 3)
        if own_session:
            spark.stop()

    step = time.perf_counter()
    errors = status[status["status"] == "error"][
        ["uniprot_id", "error_type", "message"]
    ].reset_index(drop=True)
    errors.to_parquet(output / "inference_errors.parquet", index=False)
    ok = status[status["status"] == "ok"]
    models = {}
    for namespace, group in ok.groupby("namespace"):
        models[str(namespace)] = {
            "embedding_dim": int(group["embedding_dim"].iloc[0]),
            "proteins": int(group["uniprot_id"].nunique()),
        }
    timings["write_seconds"] = round(time.perf_counter() - step, 3)
    timings["total_seconds"] = round(
        sum(value for key, value in timings.items() if key != "total_seconds"), 3
    )

    proteins_ok = int(ok["uniprot_id"].nunique()) if len(ok) else 0
    proteins_failed = int(errors["uniprot_id"].nunique()) if len(errors) else 0
    summary.update(
        {
            "proteins_ok": proteins_ok,
            "proteins_failed": proteins_failed,
            "embeddings": int(len(ok)),
            "go_predictions": int(len(ok) * 0),
            "models": models,
            "timings_seconds": timings,
            "seconds_per_protein": round(
                timings.get("inference_seconds", 0.0) / proteins_ok, 3
            )
            if proteins_ok
            else None,
        }
    )
    summary["go_predictions"] = _count_go_rows(output) if proteins_ok else 0
    summary["paths"] = {
        "embeddings": str(output / "embeddings"),
        "go_predictions": str(output / "go_predictions"),
        "inference_errors": str(output / "inference_errors.parquet"),
    }
    manifest = dict(summary)
    manifest["spark_version"] = getattr(__import__("pyspark"), "__version__", "unknown")
    with (output / "_manifest.json").open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)
        handle.write("\n")
    return summary


def _map_partition(batches, settings, output, predictor_factory=None):
    """Forward to ``udf.map_partition`` so the tests can patch it."""

    from .udf import map_partition

    return map_partition(batches, settings, output, predictor_factory)


def _count_go_rows(output: Path) -> int:
    """Count the rows of the written ``go_predictions`` parts."""

    import pyarrow.dataset as ds

    dataset = ds.dataset(str(Path(output) / "go_predictions"), format="parquet")
    return int(dataset.count_rows())


__all__ = ["JobSettings", "build_session", "read_ids", "run"]

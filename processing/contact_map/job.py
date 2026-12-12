"""Spark job that turns the residue table into contact edges (PPD-8).

Spark reads the list of UniProt IDs and spreads them over partitions. Each
partition loads the residue rows of its proteins with pyarrow, computes the
contact map and writes Parquet with pyarrow. The writer is pure Python because
Spark's own local writer needs winutils.exe on Windows.
"""

from __future__ import annotations

import json
import os
import shutil
import sys
import time
import traceback
import uuid
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd

from .core import DEFAULT_THRESHOLD, contact_map, distance_matrix, edges_from_matrix

APP_NAME = "protein3d-ppd8-contact-map"

RESIDUE_INPUT_COLUMNS: tuple[str, ...] = (
    "uniprot_id",
    "residue_index",
    "ca_x",
    "ca_y",
    "ca_z",
    "is_missing_ca",
)

# column name -> pandas dtype
EDGE_FIELDS: tuple[tuple[str, str], ...] = (
    ("uniprot_id", "string"),
    ("i", "int32"),
    ("j", "int32"),
    ("distance", "float64"),
)

EDGE_COLUMNS: tuple[str, ...] = tuple(name for name, _ in EDGE_FIELDS)


@dataclass
class JobSettings:
    residues_path: Path
    output: Path
    errors_dir: Path | None = None
    threshold: float = DEFAULT_THRESHOLD
    matrices_dir: Path | None = None
    matrix_ids: list[str] | None = None
    """Write a dense ``.npy`` matrix only for these IDs (all IDs when empty)."""
    ids: list[str] | None = None
    limit: int | None = None
    partitions: int | None = None
    master: str = "local[*]"
    driver_memory: str = "2g"
    shuffle_partitions: int = 32
    app_name: str = APP_NAME
    min_degree: float = 1.0
    max_degree: float = 50.0

    def __post_init__(self) -> None:
        self.residues_path = Path(self.residues_path)
        self.output = Path(self.output)
        self.errors_dir = (
            Path(self.errors_dir) if self.errors_dir else self.output / "_errors"
        )
        self.matrices_dir = Path(self.matrices_dir) if self.matrices_dir else None
        if self.matrix_ids is not None:
            self.matrix_ids = sorted(set(self.matrix_ids))


def build_session(settings: JobSettings):
    """Create a Spark session. Set the Python worker path for venv setups."""

    os.environ.setdefault("PYSPARK_PYTHON", sys.executable)
    os.environ.setdefault("PYSPARK_DRIVER_PYTHON", sys.executable)

    from pyspark.sql import SparkSession

    builder = (
        SparkSession.builder.master(settings.master)
        .appName(settings.app_name)
        .config("spark.sql.shuffle.partitions", str(settings.shuffle_partitions))
        .config("spark.driver.memory", settings.driver_memory)
        .config("spark.pyspark.python", sys.executable)
        .config("spark.sql.execution.arrow.pyspark.enabled", "true")
    )
    if settings.master.startswith("local"):
        builder = builder.config("spark.ui.enabled", "false")
    spark = builder.getOrCreate()
    spark.sparkContext.setLogLevel("ERROR")
    return spark


def read_residue_ids(
    path: Path, ids: list[str] | None = None, limit: int | None = None
) -> pd.DataFrame:
    """Return the distinct UniProt IDs in the residue table."""

    import pyarrow.dataset as ds

    dataset = ds.dataset(str(path), format="parquet")
    found: set[str] = set()
    for batch in dataset.to_batches(columns=["uniprot_id"]):
        found.update(batch.column("uniprot_id").to_pylist())

    wanted = set(ids) if ids else None
    values = sorted(found) if wanted is None else sorted(found & wanted)
    if limit:
        values = values[:limit]
    return pd.DataFrame({"uniprot_id": pd.Series(values, dtype="string")})


def _coords(group: pd.DataFrame) -> np.ndarray:
    """Return the ordered Cα coordinates of one protein."""

    rows = group.sort_values("residue_index", kind="stable")
    missing = rows["is_missing_ca"].fillna(False).astype(bool)
    rows = rows[~missing]
    coords = rows[["ca_x", "ca_y", "ca_z"]].to_numpy(dtype="float64")
    if len(coords) < 2:
        raise ValueError(f"only {len(coords)} residue(s) with a Cα atom")
    return coords


def _cast_edges(frame: pd.DataFrame) -> pd.DataFrame:
    out = frame.copy()
    for name, dtype in EDGE_FIELDS:
        out[name] = out[name].astype(dtype)
    return out[list(EDGE_COLUMNS)]


def _write_errors(errors_dir: str, errors: list[dict]) -> None:
    if not errors:
        return
    target = Path(errors_dir)
    target.mkdir(parents=True, exist_ok=True)
    path = target / f"part-{uuid.uuid4().hex}.jsonl"
    with path.open("w", encoding="utf-8") as handle:
        for error in errors:
            handle.write(json.dumps(error) + "\n")


def _write_stats(output: str, stats: list[dict]) -> None:
    if not stats:
        return
    target = Path(output) / "_stats"
    target.mkdir(parents=True, exist_ok=True)
    path = target / f"part-{uuid.uuid4().hex}.jsonl"
    with path.open("w", encoding="utf-8") as handle:
        for entry in stats:
            handle.write(json.dumps(entry) + "\n")


def _contact_partition(
    rows: Iterable,
    residues_path: str,
    output: str,
    errors_dir: str,
    threshold: float,
    matrices_dir: str | None,
    matrix_ids: list[str] | None,
    min_degree: float,
    max_degree: float,
) -> None:
    """Compute the contact maps of one partition and write them as Parquet."""

    import pyarrow as pa
    import pyarrow.dataset as ds
    import pyarrow.parquet as pq

    ids = [row.uniprot_id for row in rows]
    if not ids:
        return

    dataset = ds.dataset(residues_path, format="parquet")
    table = dataset.to_table(
        columns=list(RESIDUE_INPUT_COLUMNS),
        filter=ds.field("uniprot_id").isin(ids),
    )
    frame = table.to_pandas()

    edges_by_prefix: dict[str, list[pd.DataFrame]] = {}
    errors: list[dict] = []
    stats: list[dict] = []
    seen: set[str] = set()

    for uniprot_id, group in frame.groupby("uniprot_id", sort=True):
        seen.add(str(uniprot_id))
        try:
            coords = _coords(group)
            matrix = contact_map(coords, threshold=threshold)
            if matrix.shape != (len(coords), len(coords)):
                raise ValueError(f"matrix shape {matrix.shape} does not match {len(coords)} residues")
            edges = edges_from_matrix(matrix, distance_matrix(coords))
        except Exception as exc:  # noqa: BLE001 - keep the job alive
            errors.append(
                {
                    "uniprot_id": str(uniprot_id),
                    "reason": f"{type(exc).__name__}: {exc}",
                    "traceback": traceback.format_exc()[-1500:],
                }
            )
            continue

        edges.insert(0, "uniprot_id", str(uniprot_id))
        edges = _cast_edges(edges)
        key = str(uniprot_id)[:2]
        edges_by_prefix.setdefault(key, []).append(edges)

        degree = 2.0 * len(edges) / len(coords)
        stats.append(
            {
                "uniprot_id": str(uniprot_id),
                "residues": int(len(coords)),
                "edges": int(len(edges)),
                "mean_degree": round(degree, 3),
                "flagged": bool(degree < min_degree or degree > max_degree),
            }
        )

        if matrices_dir and (matrix_ids is None or str(uniprot_id) in matrix_ids):
            target = Path(matrices_dir)
            target.mkdir(parents=True, exist_ok=True)
            np.save(target / f"{uniprot_id}.npy", matrix.astype(np.float32))

    for uniprot_id in ids:
        if str(uniprot_id) not in seen:
            errors.append(
                {
                    "uniprot_id": str(uniprot_id),
                    "reason": "ValueError: no residue rows for this protein",
                }
            )

    _write_errors(errors_dir, errors)
    _write_stats(output, stats)

    for prefix, frames in edges_by_prefix.items():
        combined = pd.concat(frames, ignore_index=True)
        target = Path(output) / f"uniprot_id_prefix={prefix}"
        target.mkdir(parents=True, exist_ok=True)
        writer = pq.write_table(
            pa.Table.from_pandas(combined, preserve_index=False),
            target / f"part-{uuid.uuid4().hex}.parquet",
        )
        del writer


def read_error_reports(errors_dir: Path) -> list[dict]:
    """Read the per-protein error reports written by the job."""

    reports: list[dict] = []
    if not errors_dir.exists():
        return reports
    for path in sorted(errors_dir.glob("*.jsonl")):
        with path.open("r", encoding="utf-8") as handle:
            for line in handle:
                line = line.strip()
                if line:
                    reports.append(json.loads(line))
    return reports


def _read_stats(output: Path) -> list[dict]:
    """Read the per-protein statistics written by the job."""

    entries: list[dict] = []
    stats_dir = output / "_stats"
    if not stats_dir.exists():
        return entries
    for path in sorted(stats_dir.glob("*.jsonl")):
        with path.open("r", encoding="utf-8") as handle:
            for line in handle:
                line = line.strip()
                if line:
                    entries.append(json.loads(line))
    return entries


def _write_summary(output: Path, summary: dict) -> None:
    output.mkdir(parents=True, exist_ok=True)
    compact = {
        **{key: value for key, value in summary.items() if key != "errors"},
        "errors": [
            {"uniprot_id": error["uniprot_id"], "reason": error["reason"]}
            for error in summary.get("errors", [])
        ],
    }
    (output / "_summary.json").write_text(
        json.dumps(compact, indent=2, ensure_ascii=False), encoding="utf-8"
    )


def run(settings: JobSettings, spark=None) -> dict:
    """Run the contact map job and return a summary dict."""

    started = time.perf_counter()
    own_session = spark is None
    spark = spark or build_session(settings)

    try:
        if settings.output.exists():
            shutil.rmtree(settings.output)
        settings.output.mkdir(parents=True, exist_ok=True)
        settings.errors_dir.mkdir(parents=True, exist_ok=True)
        if settings.matrices_dir:
            settings.matrices_dir.mkdir(parents=True, exist_ok=True)

        proteins = read_residue_ids(
            settings.residues_path, ids=settings.ids, limit=settings.limit
        )
        empty_summary = {
            "proteins_total": 0,
            "proteins_ok": 0,
            "proteins_failed": 0,
            "residues_total": 0,
            "edges_total": 0,
            "mean_degree": 0.0,
            "threshold": settings.threshold,
            "flagged_proteins": [],
            "duration_seconds": round(time.perf_counter() - started, 2),
            "errors": [],
        }
        if proteins.empty:
            _write_summary(settings.output, empty_summary)
            return empty_summary

        ids_df = spark.createDataFrame(proteins, schema="uniprot_id string")
        partitions = settings.partitions or min(32, max(1, len(proteins)))
        ids_df = ids_df.repartition(partitions)

        residues_path = str(settings.residues_path)
        output = str(settings.output)
        errors_dir = str(settings.errors_dir)
        matrices_dir = str(settings.matrices_dir) if settings.matrices_dir else None
        threshold = float(settings.threshold)
        min_degree = float(settings.min_degree)
        max_degree = float(settings.max_degree)
        matrix_ids = settings.matrix_ids

        ids_df.foreachPartition(
            lambda rows: _contact_partition(
                rows,
                residues_path,
                output,
                errors_dir,
                threshold,
                matrices_dir,
                matrix_ids,
                min_degree,
                max_degree,
            )
        )

        stats = _read_stats(settings.output)
        error_reports = read_error_reports(settings.errors_dir)
        residues_total = sum(entry["residues"] for entry in stats)
        edges_total = sum(entry["edges"] for entry in stats)
        summary = {
            "proteins_total": len(proteins),
            "proteins_ok": len(stats),
            "proteins_failed": len(error_reports),
            "residues_total": residues_total,
            "edges_total": edges_total,
            "mean_degree": round(2.0 * edges_total / residues_total, 3)
            if residues_total
            else 0.0,
            "threshold": threshold,
            "flagged_proteins": [
                entry["uniprot_id"] for entry in stats if entry.get("flagged")
            ],
            "duration_seconds": round(time.perf_counter() - started, 2),
            "errors": error_reports,
        }
        _write_summary(settings.output, summary)
        return summary
    finally:
        if own_session:
            spark.stop()


__all__ = [
    "EDGE_COLUMNS",
    "JobSettings",
    "build_session",
    "read_error_reports",
    "read_residue_ids",
    "run",
]

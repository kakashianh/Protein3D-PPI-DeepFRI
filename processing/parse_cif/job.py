"""Spark job that turns mmCIF files into the residue-level Parquet table.

Spark reads ``protein_records`` and spreads the files over partitions. Each
partition parses its files and writes Parquet with pyarrow. This keeps the
writer pure Python: Spark's own local writer needs winutils.exe on Windows.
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

import pandas as pd

from .parser import parse_cif
from .schema import RESIDUE_COLUMNS, cast_frame, record_schema

APP_NAME = "protein3d-ppd7-parse-cif"


@dataclass
class JobSettings:
    data_root: Path
    output: Path
    errors_dir: Path | None = None
    database_url: str = "postgresql://crawler:crawler@localhost:5434/proteins"
    proteins_path: Path | None = None
    limit: int | None = None
    ids: list[str] | None = None
    partitions: int | None = None
    master: str = "local[*]"
    driver_memory: str = "4g"
    shuffle_partitions: int = 32
    app_name: str = APP_NAME
    records: list[dict] | None = None
    """Optional records to use instead of reading ``protein_records``."""

    def __post_init__(self) -> None:
        self.data_root = Path(self.data_root)
        self.output = Path(self.output)
        self.errors_dir = Path(self.errors_dir) if self.errors_dir else self.output / "_errors"
        self.proteins_path = Path(self.proteins_path) if self.proteins_path else None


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


def fetch_records(settings: JobSettings) -> list[dict]:
    """Read parse candidates from ``protein_records``."""

    import psycopg

    query = """
        SELECT uniprot_id, source, source_id, file_path
        FROM protein_records
        WHERE status = 'downloaded' AND file_path IS NOT NULL
    """
    params: list = []
    if settings.ids:
        query += " AND uniprot_id = ANY(%s)"
        params.append(list(settings.ids))
    query += " ORDER BY uniprot_id"
    if settings.limit:
        query += " LIMIT %s"
        params.append(settings.limit)

    with psycopg.connect(settings.database_url) as conn:
        with conn.cursor() as cur:
            cur.execute(query, params)
            columns = [desc[0] for desc in cur.description]
            return [dict(zip(columns, row)) for row in cur.fetchall()]


def load_protein_lengths(path: Path | None) -> pd.DataFrame:
    """Load ``uniprot_id``/``length`` from the PPD-6 proteins table."""

    if path is None or not path.exists():
        return pd.DataFrame(
            {
                "uniprot_id": pd.Series(dtype="string"),
                "protein_length": pd.Series(dtype="int32"),
            }
        )
    import pyarrow.dataset as ds

    table = ds.dataset(str(path), format="parquet").to_table(columns=["uniprot_id", "length"])
    frame = table.to_pandas()
    frame = frame.rename(columns={"length": "protein_length"})
    frame["protein_length"] = frame["protein_length"].astype("int32")
    return frame


def _parse_partition(
    rows: Iterable,
    data_root: str,
    output: str,
    errors_dir: str,
) -> None:
    """Parse one partition and write it as Hive-partitioned Parquet files."""

    import pyarrow as pa
    import pyarrow.parquet as pq

    groups: dict[tuple[str, str], list[pd.DataFrame]] = {}
    errors: list[dict] = []

    for row in rows:
        path = os.path.join(data_root, str(row.file_path))
        try:
            result = parse_cif(
                path,
                row.uniprot_id,
                row.source or "unknown",
                row.source_id or "",
                row.protein_length,
            )
        except Exception as exc:  # noqa: BLE001 - parser should not raise, keep the job alive
            errors.append(
                {
                    "uniprot_id": row.uniprot_id,
                    "source_id": row.source_id,
                    "file_path": row.file_path,
                    "reason": f"{type(exc).__name__}: {exc}",
                    "traceback": traceback.format_exc()[-1500:],
                }
            )
            continue
        if result.error:
            errors.append(
                {
                    "uniprot_id": row.uniprot_id,
                    "source_id": row.source_id,
                    "file_path": row.file_path,
                    "reason": result.error,
                }
            )
            continue
        key = (row.source or "unknown", row.uniprot_id[:2])
        groups.setdefault(key, []).append(result.frame)

    if errors:
        target = Path(errors_dir)
        target.mkdir(parents=True, exist_ok=True)
        with (target / f"part-{uuid.uuid4().hex}.jsonl").open("w", encoding="utf-8") as handle:
            for error in errors:
                handle.write(json.dumps(error) + "\n")

    for (source, prefix), frames in groups.items():
        frame = cast_frame(pd.concat(frames, ignore_index=True))
        # ``source`` and the ID prefix live in the directory names, not in the
        # files: a Hive partition column must not clash with a data column.
        frame = frame.drop(columns=["source"])
        target = Path(output) / f"source={source}" / f"uniprot_id_prefix={prefix}"
        target.mkdir(parents=True, exist_ok=True)
        table = pa.Table.from_pandas(frame, preserve_index=False)
        pq.write_table(table, target / f"part-{uuid.uuid4().hex}.parquet")


def read_error_reports(errors_dir: Path) -> list[dict]:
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


def _collect_stats(output: Path) -> tuple[int, int, int]:
    """Return residue rows, distinct proteins and proteins with a mismatch."""

    import pyarrow.dataset as ds

    if not output.exists():
        return 0, 0, 0
    dataset = ds.dataset(str(output), format="parquet")
    residues = 0
    proteins: set[str] = set()
    mismatched: set[str] = set()
    for batch in dataset.to_batches(columns=["uniprot_id", "sequence_mismatch"]):
        residues += batch.num_rows
        ids = batch.column("uniprot_id").to_pylist()
        flags = batch.column("sequence_mismatch").to_pylist()
        proteins.update(ids)
        mismatched.update(
            protein for protein, flag in zip(ids, flags) if flag
        )
    return residues, len(proteins), len(mismatched)


def run(settings: JobSettings, spark=None) -> dict:
    """Run the parse job and return a summary dict."""

    started = time.perf_counter()
    own_session = spark is None
    spark = spark or build_session(settings)

    try:
        if settings.output.exists():
            shutil.rmtree(settings.output)
        settings.output.mkdir(parents=True, exist_ok=True)
        settings.errors_dir.mkdir(parents=True, exist_ok=True)

        records = settings.records if settings.records is not None else fetch_records(settings)
        lengths = load_protein_lengths(settings.proteins_path)
        records_frame = pd.DataFrame(records)
        if records_frame.empty:
            summary = {
                "files_total": 0,
                "files_ok": 0,
                "files_failed": 0,
                "residues_total": 0,
                "proteins_total": 0,
                "proteins_with_mismatch": 0,
                "duration_seconds": round(time.perf_counter() - started, 2),
                "errors": [],
            }
            _write_summary(settings.output, summary)
            return summary

        records_frame = records_frame.merge(lengths, on="uniprot_id", how="left")
        records_frame["protein_length"] = records_frame["protein_length"].astype("Int64")

        records_df = spark.createDataFrame(
            records_frame[["uniprot_id", "source", "source_id", "file_path", "protein_length"]],
            schema=record_schema(),
        )
        if settings.partitions:
            records_df = records_df.repartition(settings.partitions)
        else:
            records_df = records_df.repartition(min(32, max(1, len(records_frame))))

        data_root = str(settings.data_root)
        output = str(settings.output)
        errors_dir = str(settings.errors_dir)
        records_df.foreachPartition(
            lambda rows: _parse_partition(rows, data_root, output, errors_dir)
        )

        residues_total, proteins_total, mismatch_total = _collect_stats(settings.output)
        error_reports = read_error_reports(settings.errors_dir)
        summary = {
            "files_total": len(records_frame),
            "files_ok": proteins_total,
            "files_failed": len(error_reports),
            "residues_total": residues_total,
            "proteins_total": proteins_total,
            "proteins_with_mismatch": mismatch_total,
            "duration_seconds": round(time.perf_counter() - started, 2),
            "errors": error_reports,
        }
        _write_summary(settings.output, summary)
        return summary
    finally:
        if own_session:
            spark.stop()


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


__all__ = [
    "JobSettings",
    "build_session",
    "fetch_records",
    "load_protein_lengths",
    "read_error_reports",
    "run",
    "RESIDUE_COLUMNS",
]

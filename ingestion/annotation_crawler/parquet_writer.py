"""Parquet output for the three PPD-6 tables."""

from __future__ import annotations

from collections.abc import Iterable, Iterator
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

PROTEIN_SCHEMA = pa.schema(
    [
        ("uniprot_id", pa.string()),
        ("entry_name", pa.string()),
        ("gene_name", pa.string()),
        ("sequence", pa.string()),
        ("length", pa.int64()),
        ("source_version", pa.string()),
        ("download_date", pa.string()),
    ]
)

GO_ANNOTATION_SCHEMA = pa.schema(
    [
        ("uniprot_id", pa.string()),
        ("go_id", pa.string()),
        ("go_name", pa.string()),
        ("namespace", pa.string()),
        ("evidence_code", pa.string()),
        ("qualifier", pa.string()),
        ("is_negative", pa.bool_()),
        ("source", pa.string()),
        ("source_version", pa.string()),
        ("download_date", pa.string()),
    ]
)

PPI_EDGE_SCHEMA = pa.schema(
    [
        ("protein_a", pa.string()),
        ("protein_b", pa.string()),
        ("combined_score", pa.int64()),
        ("source", pa.string()),
        ("source_version", pa.string()),
        ("download_date", pa.string()),
    ]
)


def _chunks(rows: Iterable[dict], size: int) -> Iterator[list[dict]]:
    buffer: list[dict] = []
    for row in rows:
        buffer.append(row)
        if len(buffer) >= size:
            yield buffer
            buffer = []
    if buffer:
        yield buffer


class ParquetWriter:
    """Writes rows to ``part-XXXX.parquet`` files in a directory.

    Old part files are removed first, so a re-run does not mix data from two
    different downloads.
    """

    def __init__(self, directory: Path, schema: pa.Schema, rows_per_file: int = 100_000) -> None:
        self.directory = Path(directory)
        self.schema = schema
        self.rows_per_file = max(1, rows_per_file)

    def write(self, rows: Iterable[dict]) -> list[Path]:
        self.directory.mkdir(parents=True, exist_ok=True)
        for old in self.directory.glob("part-*.parquet"):
            old.unlink()

        written: list[Path] = []
        for index, chunk in enumerate(_chunks(rows, self.rows_per_file)):
            table = pa.Table.from_pylist(chunk, schema=self.schema)
            path = self.directory / f"part-{index:04d}.parquet"
            pq.write_table(table, path, compression="snappy")
            written.append(path)
        return written


def read_rows(directory: Path, columns: list[str] | None = None) -> Iterator[dict]:
    directory = Path(directory)
    if not directory.is_dir():
        return iter(())
    return iter(pq.read_table(directory, columns=columns).to_pylist())


def count_rows(directory: Path) -> int:
    directory = Path(directory)
    if not directory.is_dir():
        return 0
    return sum(pq.ParquetFile(path).metadata.num_rows for path in directory.glob("part-*.parquet"))

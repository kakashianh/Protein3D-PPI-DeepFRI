from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from contact_map.job import JobSettings, read_error_reports, read_residue_ids, run


@pytest.fixture(scope="module")
def spark():
    pytest.importorskip("pyspark")
    import os
    import sys

    os.environ.setdefault("PYSPARK_PYTHON", sys.executable)
    os.environ.setdefault("PYSPARK_DRIVER_PYTHON", sys.executable)
    from pyspark.sql import SparkSession

    session = (
        SparkSession.builder.master("local[1]")
        .appName("contact-map-test")
        .config("spark.ui.enabled", "false")
        .config("spark.sql.shuffle.partitions", "2")
        .config("spark.driver.memory", "1g")
        .getOrCreate()
    )
    session.sparkContext.setLogLevel("ERROR")
    yield session
    session.stop()


def residue_row(uniprot_id: str, index: int, x: float, y: float, z: float, missing: bool = False):
    return {
        "uniprot_id": uniprot_id,
        "residue_index": index,
        "ca_x": x,
        "ca_y": y,
        "ca_z": z,
        "is_missing_ca": missing,
    }


def write_residues(root: Path, rows: list[dict]) -> Path:
    """Write a small residue table with the columns the job reads."""

    target = root / "processed" / "residues"
    target.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame(rows)
    frame["is_missing_ca"] = frame["is_missing_ca"].astype(bool)
    frame.to_parquet(target / "part-0.parquet", index=False)
    return target


def linear_chain(uniprot_id: str, count: int, spacing: float = 3.8) -> list[dict]:
    return [
        residue_row(uniprot_id, index, index * spacing, 0.0, 0.0)
        for index in range(count)
    ]


def read_edges(output: Path) -> pd.DataFrame:
    """Read the edge table and drop the Hive partition column."""

    frame = pd.read_parquet(output)
    return frame.drop(columns=["uniprot_id_prefix"], errors="ignore")


def make_settings(tmp_path: Path, residues: Path, **kwargs) -> JobSettings:
    output = tmp_path / "processed" / "contacts"
    return JobSettings(
        residues_path=residues,
        output=output,
        errors_dir=output / "_errors",
        master="local[1]",
        shuffle_partitions=2,
        partitions=2,
        **kwargs,
    )


def test_job_writes_edges_and_logs_errors(tmp_path: Path, spark) -> None:
    residues = write_residues(
        tmp_path,
        linear_chain("P00001", 4)
        + linear_chain("P00002", 3, spacing=20.0)
        + [residue_row("P00003", 0, 0.0, 0.0, 0.0)],
    )
    settings = make_settings(tmp_path, residues)

    summary = run(settings, spark=spark)

    assert summary["proteins_total"] == 3
    assert summary["proteins_ok"] == 2
    assert summary["proteins_failed"] == 1
    assert summary["residues_total"] == 7
    # chain of 4 residues 3.8 Å apart: 3 + 2 = 5 edges; the wide chain has no edge.
    assert summary["edges_total"] == 5
    assert summary["mean_degree"] == pytest.approx(2 * 5 / 7, rel=1e-3)

    edges = read_edges(settings.output)
    assert list(edges.columns) == ["uniprot_id", "i", "j", "distance"]
    assert len(edges) == 5
    assert set(edges["uniprot_id"]) == {"P00001"}
    assert (settings.output / "uniprot_id_prefix=P0").is_dir()
    assert (edges["i"] < edges["j"]).all()
    assert (edges["distance"] <= settings.threshold).all()

    reports = read_error_reports(settings.errors_dir)
    assert [report["uniprot_id"] for report in reports] == ["P00003"]
    assert "Cα" in reports[0]["reason"]

    on_disk = json.loads((settings.output / "_summary.json").read_text(encoding="utf-8"))
    assert on_disk["edges_total"] == 5


def test_missing_ca_residues_are_skipped(tmp_path: Path, spark) -> None:
    residues = write_residues(
        tmp_path,
        [
            residue_row("P00010", 0, 0.0, 0.0, 0.0),
            residue_row("P00010", 1, 3.8, 0.0, 0.0),
            residue_row("P00010", 2, 7.6, 0.0, 0.0, missing=True),
            residue_row("P00010", 3, 11.4, 0.0, 0.0),
        ],
    )
    settings = make_settings(tmp_path, residues)

    summary = run(settings, spark=spark)

    assert summary["proteins_ok"] == 1
    assert summary["residues_total"] == 3
    # 3 usable residues at x = 0, 3.8 and 11.4: neighbours touch, the pair
    # 11.4 Å apart does not. Indices are 0-based positions after the drop.
    assert summary["edges_total"] == 2
    edges = read_edges(settings.output)
    assert edges[["i", "j"]].values.tolist() == [[0, 1], [1, 2]]


def test_matrices_are_written_only_for_requested_ids(tmp_path: Path, spark) -> None:
    residues = write_residues(
        tmp_path,
        linear_chain("P00020", 3, spacing=6.0) + linear_chain("P00021", 3),
    )
    matrices = tmp_path / "processed" / "contact_maps"
    settings = make_settings(
        tmp_path, residues, matrices_dir=matrices, matrix_ids=["P00020"]
    )

    summary = run(settings, spark=spark)

    assert summary["proteins_ok"] == 2
    matrix = np.load(matrices / "P00020.npy")
    assert matrix.shape == (3, 3)
    assert matrix.dtype == np.float32
    assert np.array_equal(matrix, matrix.T)
    assert np.allclose(np.diag(matrix), 1.0)
    # 6 Å apart: neighbours touch, the two ends (12 Å) do not.
    assert (matrix[0, 1], matrix[0, 2], matrix[1, 2]) == (1.0, 0.0, 1.0)
    assert not (matrices / "P00021.npy").exists()


def test_abnormal_density_is_flagged(tmp_path: Path, spark) -> None:
    residues = write_residues(tmp_path, linear_chain("P00030", 4))
    settings = make_settings(tmp_path, residues, min_degree=5.0)

    summary = run(settings, spark=spark)

    assert summary["flagged_proteins"] == ["P00030"]


def test_read_residue_ids_filters_and_limits(tmp_path: Path) -> None:
    residues = write_residues(
        tmp_path, linear_chain("P00040", 2) + linear_chain("P00041", 2)
    )
    assert read_residue_ids(residues)["uniprot_id"].tolist() == ["P00040", "P00041"]
    assert read_residue_ids(residues, ids=["P00041"])["uniprot_id"].tolist() == ["P00041"]
    assert read_residue_ids(residues, limit=1)["uniprot_id"].tolist() == ["P00040"]


def test_empty_table_gives_empty_summary(tmp_path: Path, spark) -> None:
    residues = write_residues(tmp_path, linear_chain("P00050", 2))
    settings = make_settings(tmp_path, residues, ids=["P99999"])

    summary = run(settings, spark=spark)

    assert summary["proteins_total"] == 0
    assert summary["edges_total"] == 0
    assert summary["errors"] == []

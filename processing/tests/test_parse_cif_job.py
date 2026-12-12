from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from parse_cif.job import JobSettings, run
from test_parse_cif_parser import atom, write_cif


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
        .appName("parse-cif-test")
        .config("spark.ui.enabled", "false")
        .config("spark.sql.shuffle.partitions", "2")
        .config("spark.driver.memory", "1g")
        .getOrCreate()
    )
    session.sparkContext.setLogLevel("ERROR")
    yield session
    session.stop()


def test_job_writes_parquet_and_logs_errors(tmp_path: Path, spark) -> None:
    data_root = tmp_path / "data"
    raw = data_root / "raw"
    write_cif(
        raw / "P00001" / "pdb_1ABC.cif",
        [atom("A", 1, "MET"), atom("A", 2, "ALA")],
    )
    write_cif(
        raw / "P00002" / "pdb_2DEF.cif",
        [atom("A", 1, "GLY"), atom("A", 2, "SER"), atom("A", 3, "THR")],
    )
    bad = raw / "P00003" / "pdb_3GHI.cif"
    bad.parent.mkdir(parents=True)
    bad.write_text("data_BAD\n#\n", encoding="utf-8")

    proteins = data_root / "interim" / "proteins"
    proteins.mkdir(parents=True)
    pd.DataFrame(
        {
            "uniprot_id": ["P00001", "P00002"],
            "length": [2, 9],
            "sequence": ["MA", "GST"],
        }
    ).to_parquet(proteins / "part-0.parquet", index=False)

    records = [
        {"uniprot_id": "P00001", "source": "pdb", "source_id": "1ABC", "file_path": "raw/P00001/pdb_1ABC.cif"},
        {"uniprot_id": "P00002", "source": "pdb", "source_id": "2DEF", "file_path": "raw/P00002/pdb_2DEF.cif"},
        {"uniprot_id": "P00003", "source": "pdb", "source_id": "3GHI", "file_path": "raw/P00003/pdb_3GHI.cif"},
    ]

    output = tmp_path / "out" / "residues"
    settings = JobSettings(
        data_root=data_root,
        output=output,
        proteins_path=proteins,
        records=records,
        master="local[1]",
        driver_memory="1g",
        shuffle_partitions=2,
    )
    summary = run(settings, spark=spark)

    assert summary["files_total"] == 3
    assert summary["files_ok"] == 2
    assert summary["files_failed"] == 1
    assert summary["residues_total"] == 5
    assert summary["proteins_total"] == 2
    assert summary["proteins_with_mismatch"] == 1
    assert summary["errors"][0]["uniprot_id"] == "P00003"

    frame = pd.read_parquet(output)
    assert len(frame) == 5
    assert set(frame["uniprot_id"]) == {"P00001", "P00002"}
    assert frame.loc[frame["uniprot_id"] == "P00002", "sequence_mismatch"].all()

    assert (output / "source=pdb").is_dir()
    error_files = list((output / "_errors").glob("*.jsonl"))
    assert len(error_files) == 1
    report = json.loads(error_files[0].read_text(encoding="utf-8").splitlines()[0])
    assert report["uniprot_id"] == "P00003"

    stored = json.loads((output / "_summary.json").read_text(encoding="utf-8"))
    assert stored["residues_total"] == 5

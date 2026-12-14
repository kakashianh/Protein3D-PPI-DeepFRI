"""Tests for PPD-11. They need pandas and pyarrow, not TensorFlow or weights."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from deepfri_batch import core, job, udf
from deepfri_batch.job import JobSettings, read_ids, run

# The Spark worker unpickles the fake by module name, so the tests folder must be
# importable on both sides of the process boundary.
TESTS_DIR = str(Path(__file__).resolve().parent)
sys.path.insert(0, TESTS_DIR)
os.environ["PYTHONPATH"] = os.pathsep.join(
    filter(None, [TESTS_DIR, os.environ.get("PYTHONPATH", "")])
)
from deepfri_fakes import FakePredictor  # noqa: E402


def _write_inputs(tmp_path, ids=("P1", "P2"), length=4, failing=()):
    residues_dir = tmp_path / "residues" / "source=pdb"
    residues_dir.mkdir(parents=True)
    rows = []
    for uniprot_id in ids:
        letters = "FAIL" if uniprot_id in failing else "ACDE"
        letters = (letters * (length // 4 + 1))[:length]
        for index, letter in enumerate(letters, start=1):
            rows.append(
                {
                    "uniprot_id": uniprot_id,
                    "residue_index": index,
                    "residue_one_letter": letter,
                    "is_missing_ca": False,
                }
            )
    pd.DataFrame(rows).to_parquet(residues_dir / "part.parquet", index=False)

    maps_dir = tmp_path / "contact_maps"
    maps_dir.mkdir()
    for uniprot_id in ids:
        np.save(maps_dir / f"{uniprot_id}.npy", np.eye(length, dtype=np.float32))

    splits = pd.DataFrame(
        {
            "uniprot_id": list(ids),
            "cluster_id": [f"c{index}" for index in range(len(ids))],
            "split": ["train"] * len(ids),
            "dataset_version": ["v1.0-demo100"] * len(ids),
            "seed": [0] * len(ids),
        }
    )
    splits_path = tmp_path / "splits.parquet"
    splits.to_parquet(splits_path, index=False)
    ids_file = tmp_path / "ids.csv"
    ids_file.write_text("uniprot_id\n" + "\n".join(ids) + "\n", encoding="utf-8")

    settings = JobSettings(
        residues_dir=residues_dir.parent,
        contact_maps_dir=maps_dir,
        splits_path=splits_path,
        id_file=ids_file,
        output=tmp_path / "out",
        models_dir=tmp_path / "models",
        namespaces=("MF",),
        top_k=1,
        dataset_version="v1.0-demo100",
        inference_version="test-version",
        batch_size=1,
        partitions=2,
    )
    return settings


def test_read_ids_skips_header(tmp_path):
    path = tmp_path / "ids.csv"
    path.write_text("uniprot_id\nP1\n\nP2\n", encoding="utf-8")
    assert read_ids(path) == ["P1", "P2"]


def test_inference_version_changes_with_weights(tmp_path):
    models = tmp_path / "models"
    models.mkdir()
    (models / "model_config.json").write_text("{}", encoding="utf-8")
    first = core.inference_version(models)
    (models / "mf.hdf5").write_bytes(b"weights")
    second = core.inference_version(models)
    assert first.startswith("deepfri-gcn-cpu")
    assert first != second
    assert second == core.inference_version(models)


def test_predict_batch_isolates_one_failing_protein(tmp_path):
    settings = _write_inputs(tmp_path, ids=("P1", "P2"), failing=("P2",)).resolved()
    frame = core.build_input_frame(
        ["P1", "P2"],
        {"P1": "pdb", "P2": "pdb"},
        {"P1": "train", "P2": "test"},
        settings.contact_maps_dir,
        settings.residues_dir,
        "v1.0-demo100",
        "test-version",
    )
    udf.clear_model_cache()
    embeddings, predictions, errors = udf.predict_batch(
        frame, settings.prediction_settings("test-version", "tag"), FakePredictor
    )
    assert list(embeddings["uniprot_id"]) == ["P1"]
    assert embeddings["split"].tolist() == ["train"]
    assert len(predictions) == 1
    assert predictions["go_id"].tolist() == ["GO:2"]
    assert errors["uniprot_id"].tolist() == ["P2"]
    assert errors["error_type"].tolist() == ["predict_error_mf"]


def test_predict_batch_reports_missing_and_mismatched_maps(tmp_path):
    settings = _write_inputs(tmp_path).resolved()
    (settings.contact_maps_dir / "P1.npy").unlink()
    np.save(settings.contact_maps_dir / "P2.npy", np.eye(3, dtype=np.float32))
    frame = core.build_input_frame(
        ["P1", "P2"],
        {"P1": "pdb", "P2": "pdb"},
        {},
        settings.contact_maps_dir,
        settings.residues_dir,
        "v1.0-demo100",
        "test-version",
    )
    udf.clear_model_cache()
    _, _, errors = udf.predict_batch(
        frame, settings.prediction_settings("test-version", "tag"), FakePredictor
    )
    assert dict(zip(errors["uniprot_id"], errors["error_type"])) == {
        "P1": "missing_contact_map",
        "P2": "length_mismatch",
    }


def test_predict_batch_truncates_long_protein(tmp_path):
    settings = _write_inputs(tmp_path, ids=("P1",), length=8).resolved()
    settings.max_length = 4
    frame = core.build_input_frame(
        ["P1"],
        {"P1": "alphafold"},
        {"P1": "val"},
        settings.contact_maps_dir,
        settings.residues_dir,
        "v1.0-demo100",
        "test-version",
    )
    np.save(settings.contact_maps_dir / "P1.npy", np.eye(8, dtype=np.float32))
    udf.clear_model_cache()
    embeddings, _, _ = udf.predict_batch(
        frame, settings.prediction_settings("test-version", "tag"), FakePredictor
    )
    assert int(embeddings["length"].iloc[0]) == 4
    assert bool(embeddings["truncated"].iloc[0]) is True


def test_map_partition_writes_parts_and_status(tmp_path):
    settings = _write_inputs(tmp_path, ids=("P1", "P2"), failing=("P2",)).resolved()
    frame = core.build_input_frame(
        ["P1", "P2"],
        {"P1": "pdb", "P2": "alphafold"},
        {},
        settings.contact_maps_dir,
        settings.residues_dir,
        "v1.0-demo100",
        "test-version",
    )
    udf.clear_model_cache()
    out = tmp_path / "out"
    chunks = list(
        udf.map_partition(
            [frame],
            settings.prediction_settings("test-version", "tag"),
            out,
            FakePredictor,
        )
    )
    status = pd.concat(chunks, ignore_index=True)
    assert set(status["uniprot_id"]) == {"P1", "P2"}
    assert status.loc[status["uniprot_id"] == "P1", "status"].tolist() == ["ok"]
    assert status.loc[status["uniprot_id"] == "P2", "status"].tolist() == ["error"]

    embeddings = pd.read_parquet(out / "embeddings")
    assert embeddings["uniprot_id"].tolist() == ["P1"]
    assert embeddings["embedding"].map(len).tolist() == [2]
    predictions = pd.read_parquet(out / "go_predictions")
    assert predictions["go_id"].tolist() == ["GO:2"]


def test_run_dry_run_writes_nothing(tmp_path):
    settings = _write_inputs(tmp_path).resolved()
    settings.dry_run = True
    summary = run(settings)
    assert summary["proteins_requested"] == 2
    assert summary["proteins_pending"] == 2
    assert not (tmp_path / "out").exists()


def test_run_with_spark_writes_tables_and_skips_on_rerun(tmp_path):
    pytest.importorskip("pyspark")
    settings = _write_inputs(tmp_path, ids=("P1", "P2"), failing=("P2",)).resolved()
    spark = job.build_session(settings)
    try:
        summary = run(settings, spark=spark, predictor_factory=FakePredictor)

        assert summary["proteins_ok"] == 1
        assert summary["proteins_failed"] == 1
        assert summary["embeddings"] == 1
        embeddings = pd.read_parquet(tmp_path / "out" / "embeddings")
        assert embeddings["uniprot_id"].tolist() == ["P1"]
        assert embeddings["inference_version"].tolist() == ["test-version"]

        errors = pd.read_parquet(tmp_path / "out" / "inference_errors.parquet")
        assert errors["error_type"].tolist() == ["predict_error_mf"]

        manifest = json.loads(
            (tmp_path / "out" / "_manifest.json").read_text(encoding="utf-8")
        )
        assert manifest["proteins_ok"] == 1

        again = run(settings, spark=spark, predictor_factory=FakePredictor)
        assert again["proteins_cached"] == 1
        assert again["proteins_pending"] == 1  # the failed protein runs again

        settings.force = True
        forced = run(settings, spark=spark, predictor_factory=FakePredictor)
        assert forced["proteins_pending"] == 2
    finally:
        spark.stop()

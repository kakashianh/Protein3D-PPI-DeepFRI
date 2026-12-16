"""PPD-11 smoke test: one protein through Spark and the real DeepFRI model.

Skipped unless TensorFlow and the weights are present, so the normal test run
stays fast. Run inside the image:

    DEEPFRI_MODELS_DIR=/models/deepfri/trained_models pytest -q \\
        processing/tests/test_deepfri_batch_smoke.py
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("tensorflow")
pytest.importorskip("pyspark")

from deepfri_batch.job import JobSettings, run  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[2]
SAMPLE_PATH = REPO_ROOT / "docs" / "samples" / "deepfri_output.json"
# Inside the image the weights are mounted at /models, outside the repo.
MODELS_DIR = Path(
    os.environ.get("DEEPFRI_MODELS_DIR", REPO_ROOT / "models" / "deepfri" / "trained_models")
)
DATA_ROOT = REPO_ROOT / "ingestion" / "data" / "processed"

pytestmark = pytest.mark.skipif(
    not SAMPLE_PATH.exists() or not MODELS_DIR.exists(),
    reason="sample output or DeepFRI weights are missing",
)


def test_batch_matches_single_protein_output(tmp_path):
    sample = json.loads(SAMPLE_PATH.read_text(encoding="utf-8"))
    entry = sample["proteins"][0]
    uniprot_id = entry["uniprot_id"]

    ids_file = tmp_path / "ids.csv"
    ids_file.write_text(f"uniprot_id\n{uniprot_id}\n", encoding="utf-8")

    settings = JobSettings(
        data_root=DATA_ROOT.parent,
        output=tmp_path / "out",
        models_dir=MODELS_DIR,
        id_file=ids_file,
        namespaces=("MF",),
        top_k=sample["top_k"],
        dataset_version="v1.0-demo100",
        master="local[1]",
        partitions=1,
        batch_size=1,
    )
    summary = run(settings)

    assert summary["proteins_ok"] == 1
    assert summary["proteins_failed"] == 0

    embeddings = pd.read_parquet(tmp_path / "out" / "embeddings")
    vector = np.asarray(embeddings["embedding"].iloc[0], dtype=np.float32)
    assert vector.shape == (entry["embedding_dim"],)
    assert pytest.approx(float(np.linalg.norm(vector)), abs=1e-5) == 1.0

    predictions = pd.read_parquet(tmp_path / "out" / "go_predictions")
    top = predictions.sort_values("score", ascending=False)["go_id"].tolist()
    expected = [item["go_id"] for item in entry["top_go"]["MF"]]
    assert top == expected

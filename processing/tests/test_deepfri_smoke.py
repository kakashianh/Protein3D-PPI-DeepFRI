"""PPD-10 smoke test: one protein against the stored sample output.

Skipped unless TensorFlow and the DeepFRI weights are present, so the normal
test run stays fast. Run inside the image:

    docker run --rm -v "$PWD":/workspace -v "$PWD/models":/models \
        protein3d-deepfri:0.1 pytest -q processing/tests/test_deepfri_smoke.py
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("tensorflow")

from deepfri_infer.core import load_contact_map, sequence_from_residues  # noqa: E402
from deepfri_infer.predictor import DeepFRIPredictor  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[2]
SAMPLE_PATH = REPO_ROOT / "docs" / "samples" / "deepfri_output.json"
MODELS_DIR = REPO_ROOT / "models" / "deepfri" / "trained_models"
DATA_ROOT = REPO_ROOT / "ingestion" / "data" / "processed"

pytestmark = pytest.mark.skipif(
    not SAMPLE_PATH.exists() or not MODELS_DIR.exists(),
    reason="sample output or DeepFRI weights are missing",
)


def test_sample_protein_matches_stored_output():
    sample = json.loads(SAMPLE_PATH.read_text(encoding="utf-8"))
    entry = sample["proteins"][0]
    uniprot_id = entry["uniprot_id"]
    top_k = sample["top_k"]

    residues = pd.read_parquet(DATA_ROOT / "residues")
    residues = residues[residues["uniprot_id"] == uniprot_id]
    sequence = sequence_from_residues(residues)
    matrix = load_contact_map(DATA_ROOT / "contact_maps" / f"{uniprot_id}.npy")
    assert len(sequence) == entry["length"]

    model = DeepFRIPredictor(MODELS_DIR, ontology="mf")
    prediction = model.predict(sequence, matrix)
    assert prediction["embedding"].shape == (entry["embedding_dim"],)
    assert prediction["embedding"].dtype == np.float32
    assert pytest.approx(float(np.linalg.norm(prediction["embedding"])), abs=1e-5) == 1.0

    names = [str(term) for term in model.goterms]
    scores = np.array([prediction["go_scores"][name] for name in names])
    ranked = [names[i] for i in np.argsort(scores)[::-1][:top_k]]

    expected = [item["go_id"] for item in entry["top_go"]["MF"]]
    assert ranked == expected

    for item in entry["top_go"]["MF"]:
        assert prediction["go_scores"][item["go_id"]] == pytest.approx(item["score"], abs=1e-6)

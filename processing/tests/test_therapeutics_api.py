"""Tests for the PPD-22 therapeutics API endpoints and service (no network/models)."""

from __future__ import annotations

import sys
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from api.config import Settings  # noqa: E402
from api.deps import get_settings, get_therapeutics_service  # noqa: E402
from api.errors import ApiError  # noqa: E402
from api.main import app  # noqa: E402
from api.services.therapeutics import (  # noqa: E402
    MAX_SCREEN_DRUGS,
    TherapeuticsService,
    normalize_sequence,
    normalize_smiles,
)
from therapeutics.dti import DTINet, save_checkpoint as save_dti_checkpoint  # noqa: E402
from therapeutics.screening import ScreeningError  # noqa: E402
from therapeutics.toxicity import ToxicityMLP, save_checkpoint as save_tox_checkpoint  # noqa: E402

SEQUENCE = "MKVLAAGIVGLNLGGK"
SMILES = "CC(=O)Oc1ccccc1C(=O)O"
LIBRARY = ["gefitinib", "amoxicillin", "aspirin"]


class FakeEmbedder:
    def __init__(self, dim: int = 8):
        self.dim = dim
        self.calls = 0

    def encode(self, sequences):
        self.calls += 1
        return np.full((len(sequences), self.dim), 0.1, dtype=np.float32)


def _settings(tmp_path: Path) -> Settings:
    return Settings(
        data_root=tmp_path / "data",
        milvus_db=tmp_path / "milvus_lite.db",
        janusgraph_url="ws://127.0.0.1:1/gremlin",
        predictions_dir=tmp_path / "predictions",
        primary_config="D",
        fallback_config="B",
        go_obo_path=tmp_path / "go.obo",
        deepfri_go_predictions=tmp_path / "names",
        clusters_dir=tmp_path / "clusters",
        deepfri_models_dir=tmp_path / "deepfri_models",
        max_upload_bytes=4096,
        max_top_k=100,
        max_neighbors=100,
        max_length=1500,
        cmap_threshold=10.0,
        therapeutics_models_dir=tmp_path / "models",
        therapeutics_config=tmp_path / "config.yaml",
        max_sequence_length=200,
    )


def _write_checkpoints(settings: Settings) -> None:
    tox_dir = settings.therapeutics_models_dir / "toxicity"
    dti_dir = settings.therapeutics_models_dir / "dti"
    save_tox_checkpoint(
        tox_dir / "checkpoint.pt",
        ToxicityMLP(8, 8, 0.0),
        {
            "dim": 8,
            "hidden": 8,
            "dropout": 0.0,
            "threshold": 0.5,
            "model_version": "tox-test",
        },
    )
    save_dti_checkpoint(
        dti_dir / "checkpoint.pt",
        DTINet(8, 1024, 8, 0.0),
        {
            "protein_dim": 8,
            "drug_dim": 1024,
            "hidden": 8,
            "dropout": 0.0,
            "fp_radius": 2,
            "fp_bits": 1024,
            "threshold": 7.0,
            "model_version": "dti-test",
        },
    )


def _config_loader(_path: Path) -> dict:
    return {
        "toxicity": {"esm2_model": "fake"},
        "dti": {"esm2_model": "fake"},
        "screening": {
            "target_uniprot": "P00533",
            "target_name": "EGFR",
            "drugs": list(LIBRARY),
        },
    }


def _fake_runner(calls: list):
    def runner(settings: dict, force: bool = False) -> dict:
        calls.append({"settings": settings, "force": force})
        drugs = list(settings["screening"]["drugs"])
        rows = [
            {
                "rank": index + 1,
                "drug_name": name,
                "affinity_kcal_mol": -6.0 - index * 0.5,
                "pose_file": f"ingestion/data/external/poses/{name}.pdbqt",
            }
            for index, name in enumerate(drugs)
        ]
        return {
            "target_uniprot": "P00533",
            "target_name": "EGFR",
            "box_center": [-15.994, 32.562, 16.742],
            "box_size": [22.0, 22.0, 22.0],
            "n_drugs_requested": len(rows),
            "n_drugs_docked": len(rows),
            "failed": [],
            "duration_seconds": 12.5,
            "results": rows,
        }

    return runner


@pytest.fixture
def service(tmp_path):
    settings = _settings(tmp_path)
    _write_checkpoints(settings)
    calls: list = []
    svc = TherapeuticsService(
        settings,
        embedder=FakeEmbedder(),
        config_loader=_config_loader,
        screening_runner=_fake_runner(calls),
    )
    svc.test_calls = calls  # type: ignore[attr-defined]
    return svc


@contextmanager
def _client(service, settings):
    app.dependency_overrides.clear()
    app.dependency_overrides[get_settings] = lambda: settings
    app.dependency_overrides[get_therapeutics_service] = lambda: service
    try:
        with TestClient(app) as client:
            yield client
    finally:
        app.dependency_overrides.clear()


def test_normalize_sequence_and_smiles():
    assert normalize_sequence(" mkv laa\n") == "MKVLAA"
    assert normalize_smiles("  CCO ") == "CCO"
    with pytest.raises(ApiError) as exc:
        normalize_sequence("   ")
    assert exc.value.code == "INVALID_SEQUENCE"
    with pytest.raises(ApiError) as exc:
        normalize_sequence("MKVB")
    assert exc.value.code == "INVALID_SEQUENCE"
    assert "B" in exc.value.message
    with pytest.raises(ApiError) as exc:
        normalize_sequence("A" * 201, max_length=200)
    assert exc.value.code == "INVALID_SEQUENCE"
    with pytest.raises(ApiError) as exc:
        normalize_smiles("  ")
    assert exc.value.code == "INVALID_SMILES"
    with pytest.raises(ApiError) as exc:
        normalize_smiles("C" * 1001)
    assert exc.value.code == "INVALID_SMILES"


def test_predict_toxicity_uses_checkpoint(service):
    result = service.predict_toxicity(" mkvlaagivglnlggk ")
    assert result["sequence_length"] == len(SEQUENCE)
    assert 0.0 <= result["probability"] <= 1.0
    assert result["threshold"] == 0.5
    assert result["is_toxic"] == (result["probability"] >= 0.5)
    assert result["label"] == ("toxic" if result["is_toxic"] else "non_toxic")
    assert result["model_version"] == "tox-test"
    assert service._embedder.calls == 1
    service.predict_toxicity(SEQUENCE)
    assert service._embedder.calls == 2


def test_predict_dti_valid_and_invalid_smiles(service):
    result = service.predict_dti(f" {SMILES} ", SEQUENCE)
    assert result["smiles"] == SMILES
    assert result["sequence_length"] == len(SEQUENCE)
    assert np.isfinite(result["pkd"])
    assert result["threshold"] == 7.0
    assert result["active"] == (result["pkd"] >= 7.0)
    assert result["model_version"] == "dti-test"
    with pytest.raises(ApiError) as exc:
        service.predict_dti("not_a_smiles", SEQUENCE)
    assert exc.value.status_code == 422
    assert exc.value.code == "INVALID_SMILES"


def test_screen_drugs_selection_limit_and_refresh(service, tmp_path):
    result = service.screen_drugs(drugs=["aspirin", "gefitinib"], limit=1, refresh=True)
    assert result["target_uniprot"] == "P00533"
    assert result["n_drugs_requested"] == 1
    assert [row["drug_name"] for row in result["results"]] == ["aspirin"]
    assert result["results"][0]["rank"] == 1
    assert result["box_center"] == [-15.994, 32.562, 16.742]
    call = service.test_calls[0]
    assert call["settings"]["screening"]["drugs"] == ["aspirin"]
    assert call["force"] is True
    assert LIBRARY == ["gefitinib", "amoxicillin", "aspirin"]

    default_result = service.screen_drugs()
    assert default_result["n_drugs_docked"] == 3
    assert [row["drug_name"] for row in default_result["results"]] == LIBRARY

    with pytest.raises(ApiError) as exc:
        service.screen_drugs(drugs=["unknown"])
    assert exc.value.status_code == 422 and exc.value.code == "INVALID_REQUEST"
    assert "gefitinib" in exc.value.message
    with pytest.raises(ApiError) as exc:
        service.screen_drugs(drugs=[])
    assert exc.value.code == "INVALID_REQUEST"
    with pytest.raises(ApiError) as exc:
        service.screen_drugs(drugs=["gefitinib"] * (MAX_SCREEN_DRUGS + 1))
    assert exc.value.code == "INVALID_REQUEST"


def test_service_missing_checkpoint_and_runner_error(tmp_path):
    settings = _settings(tmp_path)
    svc = TherapeuticsService(
        settings,
        embedder=FakeEmbedder(),
        config_loader=_config_loader,
    )
    with pytest.raises(ApiError) as exc:
        svc.predict_toxicity(SEQUENCE)
    assert exc.value.status_code == 503 and exc.value.code == "DEPENDENCY_UNAVAILABLE"

    _write_checkpoints(settings)

    def broken(settings, force=False):
        raise ScreeningError("obabel not found")

    svc = TherapeuticsService(
        settings,
        embedder=FakeEmbedder(),
        config_loader=_config_loader,
        screening_runner=broken,
    )
    with pytest.raises(ApiError) as exc:
        svc.screen_drugs()
    assert exc.value.status_code == 503 and exc.value.code == "DEPENDENCY_UNAVAILABLE"


def test_api_toxicity_endpoint(service, tmp_path):
    settings = _settings(tmp_path)
    with _client(service, settings) as client:
        response = client.post("/predict/toxicity", json={"sequence": SEQUENCE})
        assert response.status_code == 200
        body = response.json()
        assert body["sequence_length"] == len(SEQUENCE)
        assert body["model_version"] == "tox-test"
        assert "probability" in body and "label" in body

        bad = client.post("/predict/toxicity", json={"sequence": "MKVB"})
        assert bad.status_code == 422
        assert bad.json()["error"]["code"] == "INVALID_SEQUENCE"

        empty = client.post("/predict/toxicity", json={"sequence": ""})
        assert empty.status_code == 422
        assert empty.json()["error"]["code"] == "INVALID_REQUEST"


def test_api_dti_endpoint(service, tmp_path):
    settings = _settings(tmp_path)
    with _client(service, settings) as client:
        response = client.post(
            "/predict/dti", json={"smiles": SMILES, "sequence": SEQUENCE}
        )
        assert response.status_code == 200
        body = response.json()
        assert body["smiles"] == SMILES
        assert body["model_version"] == "dti-test"
        assert isinstance(body["active"], bool)

        bad = client.post(
            "/predict/dti", json={"smiles": "not_a_smiles", "sequence": SEQUENCE}
        )
        assert bad.status_code == 422
        assert bad.json()["error"]["code"] == "INVALID_SMILES"


def test_api_screen_endpoint(service, tmp_path):
    settings = _settings(tmp_path)
    with _client(service, settings) as client:
        response = client.post(
            "/drugs/screen", json={"drugs": ["gefitinib", "aspirin"], "limit": 2}
        )
        assert response.status_code == 200
        body = response.json()
        assert body["n_drugs_requested"] == 2
        assert [row["drug_name"] for row in body["results"]] == [
            "gefitinib",
            "aspirin",
        ]
        assert body["failed"] == []

        unknown = client.post("/drugs/screen", json={"drugs": ["nope"]})
        assert unknown.status_code == 422
        assert unknown.json()["error"]["code"] == "INVALID_REQUEST"

        bad_limit = client.post("/drugs/screen", json={"limit": 0})
        assert bad_limit.status_code == 422
        assert bad_limit.json()["error"]["code"] == "INVALID_REQUEST"


def test_openapi_lists_therapeutics_endpoints(service, tmp_path):
    settings = _settings(tmp_path)
    with _client(service, settings) as client:
        response = client.get("/openapi.json")
        assert response.status_code == 200
        paths = set(response.json()["paths"])
        assert {
            "/predict/toxicity",
            "/predict/dti",
            "/drugs/screen",
            "/predict",
            "/predict/structure",
        } <= paths

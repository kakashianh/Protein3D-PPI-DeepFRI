"""Tests for the PPD-21 Streamlit demo UI client and form checks."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest
import requests

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from ui.api_client import (  # noqa: E402
    ApiClient,
    ApiClientError,
    MAX_UPLOAD_BYTES,
    SCREEN_TIMEOUT,
    THERAPEUTICS_DRUGS,
    validate_sequence,
    validate_smiles_input,
    validate_structure_upload,
    validate_uniprot_id,
)


class FakeResponse:
    def __init__(self, status_code: int = 200, payload=None, text: str = ""):
        self.status_code = status_code
        self._payload = payload
        self.text = text

    def json(self):
        if isinstance(self._payload, Exception):
            raise self._payload
        return self._payload


class FakeSession:
    def __init__(self, response=None, error: Exception | None = None):
        self.response = response
        self.error = error
        self.calls: list[dict] = []

    def request(self, method: str, url: str, **kwargs):
        self.calls.append({"method": method, "url": url, "kwargs": kwargs})
        if self.error is not None:
            raise self.error
        return self.response


def _client(response=None, error=None, **kwargs):
    session = FakeSession(response=response, error=error)
    return ApiClient("http://api.test/", session=session, **kwargs), session


def test_health_ok_uses_get_and_returns_body():
    body = {
        "status": "ok",
        "services": {
            "milvus": {"status": "ok", "records": 300},
            "janusgraph": {"status": "ok", "proteins": 15987},
        },
    }
    client, session = _client(FakeResponse(200, body))

    assert client.health() == body
    call = session.calls[0]
    assert call["method"] == "GET"
    assert call["url"] == "http://api.test/health"
    assert call["kwargs"]["timeout"] == client.timeout


def test_health_503_returns_unavailable_body_without_raising():
    body = {
        "status": "unavailable",
        "services": {"milvus": {"status": "ok"}, "janusgraph": {"status": "unavailable"}},
        "error": {"code": "DEPENDENCY_UNAVAILABLE", "message": "One or more dependencies are unavailable"},
    }
    client, _ = _client(FakeResponse(503, body))

    assert client.health() == body


def test_predict_sends_json_payload():
    response_body = {
        "uniprot_id": "P04637",
        "gene_name": "TP53",
        "go_predictions": [],
        "similar_proteins": [],
        "cluster": None,
        "model_version": "ablation-D-graphsage-0.1",
    }
    client, session = _client(FakeResponse(200, response_body))

    assert client.predict(" P04637 ", 3) == response_body
    call = session.calls[0]
    assert call["method"] == "POST"
    assert call["url"] == "http://api.test/predict"
    assert call["kwargs"]["json"] == {"uniprot_id": "P04637", "top_k": 3}


@pytest.mark.parametrize(
    ("status", "code"),
    [
        (404, "PROTEIN_NOT_FOUND"),
        (422, "INVALID_UNIPROT_ID"),
        (500, "INTERNAL_ERROR"),
        (503, "DEPENDENCY_UNAVAILABLE"),
    ],
)
def test_http_errors_raise_with_code_and_status(status, code):
    client, _ = _client(
        FakeResponse(status, {"error": {"code": code, "message": "boom"}})
    )

    with pytest.raises(ApiClientError) as exc_info:
        client.predict("P09999", 5)

    assert exc_info.value.code == code
    assert exc_info.value.status == status
    assert exc_info.value.message == "boom"


def test_http_error_without_error_object_falls_back_to_status_code():
    client, _ = _client(FakeResponse(502, {"detail": "bad gateway"}, text="bad gateway"))

    with pytest.raises(ApiClientError) as exc_info:
        client.cluster("P04637")

    assert exc_info.value.code == "HTTP_502"
    assert exc_info.value.status == 502


def test_non_json_error_response_uses_text_and_str_format():
    client, _ = _client(
        FakeResponse(503, ValueError("no json"), text="  Service Unavailable  ")
    )

    with pytest.raises(ApiClientError) as exc_info:
        client.predict("P04637", 2)

    assert exc_info.value.code == "HTTP_503"
    assert exc_info.value.message == "Service Unavailable"
    assert str(exc_info.value) == "HTTP_503: Service Unavailable"


def test_invalid_json_success_raises_invalid_response():
    client, _ = _client(FakeResponse(200, ValueError("no json"), text="oops"))

    with pytest.raises(ApiClientError) as exc_info:
        client.predict("P04637", 2)

    assert exc_info.value.code == "INVALID_RESPONSE"
    assert exc_info.value.status == 200


def test_connection_and_timeout_errors_raise_api_unavailable():
    client, _ = _client(error=requests.Timeout("timed out"))

    with pytest.raises(ApiClientError) as exc_info:
        client.health()

    assert exc_info.value.code == "API_UNAVAILABLE"
    assert exc_info.value.status is None
    assert "http://api.test" in exc_info.value.message


def test_predict_structure_sends_form_fields_and_upload_timeout():
    body = {
        "uniprot_id": "P12345",
        "filename": "protein.cif",
        "length": 3,
        "truncated": False,
        "go_predictions": [],
        "similar_proteins": [],
        "model_version": "deepfri-gcn-cpu-0.1",
        "stored": True,
    }
    client, session = _client(FakeResponse(200, body), upload_timeout=150)

    result = client.predict_structure(
        "protein.cif", b"data_x\n", 5, store=True, uniprot_id=" P12345 "
    )

    assert result == body
    call = session.calls[0]
    assert call["method"] == "POST"
    assert call["url"] == "http://api.test/predict/structure"
    assert call["kwargs"]["data"] == {
        "top_k": "5",
        "store": "true",
        "uniprot_id": "P12345",
    }
    assert call["kwargs"]["files"] == {"file": ("protein.cif", b"data_x\n")}
    assert call["kwargs"]["timeout"] == 150


def test_predict_structure_defaults_store_false_and_omits_uniprot_id():
    client, session = _client(FakeResponse(200, {"filename": "a.pdb"}))

    client.predict_structure("a.pdb", b"ATOM", 2)

    call = session.calls[0]
    assert call["kwargs"]["data"] == {"top_k": "2", "store": "false"}


def test_predict_structure_returns_file_too_large_error():
    client, _ = _client(
        FakeResponse(413, {"error": {"code": "FILE_TOO_LARGE", "message": "File exceeds limit"}})
    )

    with pytest.raises(ApiClientError) as exc_info:
        client.predict_structure("a.cif", b"data", 5)

    assert exc_info.value.code == "FILE_TOO_LARGE"
    assert exc_info.value.status == 413


def test_neighbors_and_cluster_build_urls_and_params():
    client, session = _client(FakeResponse(200, {"neighbors": []}))
    client.neighbors("P04637", hops=2, limit=5)
    client.cluster("P04637")

    neighbors_call, cluster_call = session.calls
    assert neighbors_call["method"] == "GET"
    assert neighbors_call["url"] == "http://api.test/protein/P04637/neighbors"
    assert neighbors_call["kwargs"]["params"] == {"hops": 2, "limit": 5}
    assert cluster_call["url"] == "http://api.test/protein/P04637/cluster"


def test_uniprot_id_validation():
    assert validate_uniprot_id("") is not None
    assert validate_uniprot_id("   ") is not None
    assert validate_uniprot_id(None) is not None
    assert validate_uniprot_id("P04637") is None


@pytest.mark.parametrize(
    ("filename", "content", "store", "uid"),
    [
        pytest.param("", b"ATOM", False, None, id="no_file"),
        pytest.param("protein.txt", b"ATOM", False, None, id="bad_extension"),
        pytest.param("protein.pdb", b"", False, None, id="empty_file"),
        pytest.param(
            "protein.pdb", b"x" * (MAX_UPLOAD_BYTES + 1), False, None, id="too_large"
        ),
        pytest.param("protein.pdb", b"ATOM", True, "", id="store_without_uid"),
        pytest.param("protein.pdb", b"ATOM", True, "   ", id="store_with_blank_uid"),
    ],
)
def test_structure_upload_validation_rejects_bad_forms(filename, content, store, uid):
    assert validate_structure_upload(filename, content, store, uid) is not None


def test_structure_upload_validation_accepts_valid_forms():
    assert validate_structure_upload("protein.pdb", b"ATOM", False, None) is None
    assert validate_structure_upload("protein.cif", b"data_x", True, "P12345") is None
    assert validate_structure_upload("protein.mmcif", b"data_x", False, "") is None


def test_therapeutics_client_methods_and_timeouts():
    client, session = _client(FakeResponse(200, {"probability": 0.9}), screen_timeout=600)

    assert client.predict_toxicity(" mkvlaa ") == {"probability": 0.9}
    client.predict_dti(" CCO ", " mkvlaa ")
    client.screen_drugs(drugs=["gefitinib", "aspirin"], limit=2, refresh=True)
    client.screen_drugs()

    calls = session.calls
    assert calls[0]["method"] == "POST"
    assert calls[0]["url"] == "http://api.test/predict/toxicity"
    assert calls[0]["kwargs"]["json"] == {"sequence": "mkvlaa"}
    assert calls[1]["url"] == "http://api.test/predict/dti"
    assert calls[1]["kwargs"]["json"] == {"smiles": "CCO", "sequence": "mkvlaa"}
    assert calls[2]["url"] == "http://api.test/drugs/screen"
    assert calls[2]["kwargs"]["json"] == {
        "refresh": True,
        "drugs": ["gefitinib", "aspirin"],
        "limit": 2,
    }
    assert calls[2]["kwargs"]["timeout"] == 600
    assert calls[3]["kwargs"]["json"] == {"refresh": False}
    assert calls[3]["kwargs"]["timeout"] == 600
    assert SCREEN_TIMEOUT == 900.0


def test_therapeutics_form_validation_and_drug_library():
    assert validate_sequence("") is not None
    assert validate_sequence("   ") is not None
    assert validate_sequence(None) is not None
    assert validate_sequence("MKV") is None
    assert validate_smiles_input("") is not None
    assert validate_smiles_input("  ") is not None
    assert validate_smiles_input(None) is not None
    assert validate_smiles_input("CCO") is None
    assert len(THERAPEUTICS_DRUGS) == 12
    assert "gefitinib" in THERAPEUTICS_DRUGS and "amoxicillin" in THERAPEUTICS_DRUGS

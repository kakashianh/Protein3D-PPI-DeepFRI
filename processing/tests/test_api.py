"""Tests for PPD-20 FastAPI endpoints and services."""

from __future__ import annotations

import dataclasses
import sys
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from fastapi.testclient import TestClient

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from api.config import Settings  # noqa: E402
from api.deps import (  # noqa: E402
    get_cluster_service,
    get_graph_service,
    get_inference_service,
    get_settings,
)
from api.errors import ApiError  # noqa: E402
from api.main import app  # noqa: E402
from api.services.go_names import GoNameLookup  # noqa: E402
from api.services.inference import InferenceService  # noqa: E402
from parse_cif.parser import parse_pdb  # noqa: E402
from vector_db import ProteinVectorStore  # noqa: E402
from vector_db.schema import CollectionSettings  # noqa: E402

PREDICTION_COLUMNS = [
    "uniprot_id",
    "go_id",
    "score",
    "namespace",
    "split",
    "model_version",
]

OBO_TEXT = """format-version: 1.2

[Term]
id: GO:0000001
name: DNA repair
namespace: biological_process

[Term]
id: GO:0000002
name: obsolete term
namespace: molecular_function
is_obsolete: true

[Term]
id: GO:0000003
name: binding
namespace: molecular_function

[Term]
id: GO:0000004
name: nucleus
namespace: cellular_component
"""

PDB_TEXT = """\
ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 10.00           C
ATOM      2  CA  VAL A   2       3.000   0.000   0.000  1.00 10.00           C
ATOM      3  CA  GLY A   3       3.000   3.000   0.000  1.00 10.00           C
END
"""

CIF_TEXT = """\
data_test
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 C CA . ALA A 1 ? 0.0 0.0 0.0 1.0 10.0 1 ALA A CA 1
ATOM 2 C CA . VAL A 2 ? 3.0 0.0 0.0 1.0 10.0 2 VAL A CA 1
ATOM 3 C CA . GLY A 3 ? 3.0 3.0 0.0 1.0 10.0 3 GLY A CA 1
#
"""


def _write_predictions(settings, config_id, namespace, rows):
    path = (
        settings.predictions_dir
        / config_id
        / namespace
        / "predictions_seed0.parquet"
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame(rows, columns=PREDICTION_COLUMNS)
    frame.to_parquet(path, index=False)


def _records(uniprot_id, gene_name, version="deepfri-gcn-cpu-0.1"):
    records = []
    for namespace in ("MF", "BP", "CC"):
        rng = np.random.default_rng(sum(ord(char) for char in uniprot_id + namespace))
        vector = rng.normal(size=1536).astype(np.float32)
        vector /= np.linalg.norm(vector)
        records.append(
            {
                "id": f"{uniprot_id}:{namespace}",
                "uniprot_id": uniprot_id,
                "namespace": namespace,
                "embedding": vector.tolist(),
                "gene_name": gene_name,
                "structure_source": "pdb",
                "go_predicted": "",
                "namespace_top": "MF",
                "inference_version": version,
                "updated_at": 1,
            }
        )
    return records


def _build_env(tmp_path):
    settings = Settings(
        data_root=tmp_path,
        milvus_db=tmp_path / "milvus_lite.db",
        janusgraph_url="ws://127.0.0.1:1/gremlin",
        predictions_dir=tmp_path / "predictions",
        primary_config="D",
        fallback_config="B",
        go_obo_path=tmp_path / "go.obo",
        deepfri_go_predictions=tmp_path / "missing_names",
        clusters_dir=tmp_path / "clusters",
        deepfri_models_dir=tmp_path / "models",
        max_upload_bytes=4096,
        max_top_k=100,
        max_neighbors=100,
        max_length=1500,
        cmap_threshold=10.0,
    )
    settings.go_obo_path.write_text(OBO_TEXT, encoding="utf-8")

    store = ProteinVectorStore(settings.milvus_db, CollectionSettings(dim=1536))
    store.upsert(
        _records("P00001", "GENE1")
        + _records("P00002", "GENE2")
        + _records("P00003", "GENE3", version="served-upload-0.1")
    )

    d_version = "ablation-D-graphsage-0.1"
    _write_predictions(
        settings,
        "D",
        "MF",
        [
            ("P00001", "GO:0000001", 0.9, "MF", "train", d_version),
            ("P00001", "GO:0000003", 0.5, "MF", "train", d_version),
        ],
    )
    _write_predictions(
        settings,
        "D",
        "BP",
        [("P00001", "GO:0000001", 0.8, "BP", "train", d_version)],
    )
    _write_predictions(
        settings,
        "D",
        "CC",
        [("P00001", "GO:0000004", 0.7, "CC", "train", d_version)],
    )
    b_version = "ablation-B-go-head-mlp-0.1"
    _write_predictions(
        settings,
        "B",
        "MF",
        [
            ("P00001", "GO:0000003", 0.99, "MF", "train", b_version),
            ("P00002", "GO:0000003", 0.6, "MF", "train", b_version),
        ],
    )
    _write_predictions(
        settings,
        "B",
        "BP",
        [("P00002", "GO:0000001", 0.5, "BP", "train", b_version)],
    )
    _write_predictions(
        settings,
        "B",
        "CC",
        [("P00002", "GO:0000004", 0.4, "CC", "train", b_version)],
    )

    settings.clusters_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        [
            {
                "cluster_id": 0,
                "uniprot_id": "P00001",
                "gene_name": "GENE1",
                "size_cluster": 3,
                "degree": 2,
                "has_disease_gene": True,
            }
        ]
    ).to_parquet(settings.clusters_dir / "clusters.parquet", index=False)
    pd.DataFrame(
        [
            {
                "cluster_id": 0,
                "size": 3,
                "density": 0.666667,
                "n_disease_genes": 1,
                "disease_ratio": 0.5,
                "top_go_terms": "GO:0000001 (3)",
                "is_abnormal": False,
                "reason": "",
            }
        ]
    ).to_parquet(settings.clusters_dir / "cluster_stats.parquet", index=False)
    return settings


class _FakeGraph:
    def __init__(self, status="ok", rows=None, error=None):
        self.status = status
        self.rows = rows if rows is not None else [
            {"uniprot_id": "P00002", "gene_name": "GENE2", "score": 999},
            {"uniprot_id": "P00003", "gene_name": "GENE3", "score": 850},
        ]
        self.error = error

    def health(self):
        if self.status == "ok":
            return {"status": "ok", "proteins": 3}
        return {"status": "unavailable", "message": "connection refused"}

    def neighbors(self, uniprot_id, hops, limit):
        if self.error:
            raise self.error
        return self.rows[:limit]


@contextmanager
def _client(
    settings,
    graph=None,
    inference=None,
    clusters=None,
    raise_server_exceptions=True,
):
    app.dependency_overrides.clear()
    app.dependency_overrides[get_settings] = lambda: settings
    app.dependency_overrides[get_graph_service] = lambda: graph or _FakeGraph()
    if inference is not None:
        app.dependency_overrides[get_inference_service] = lambda: inference
    if clusters is not None:
        app.dependency_overrides[get_cluster_service] = lambda: clusters
    try:
        with TestClient(app, raise_server_exceptions=raise_server_exceptions) as client:
            yield client
    finally:
        app.dependency_overrides.clear()


class _FakePredictor:
    def __init__(self, namespace):
        self.namespace = namespace.upper()
        self.goterms = np.asarray(["GO:0000001", "GO:0000003"])
        self.gonames = np.asarray(["DNA repair", "binding"])

    def predict(self, sequence, matrix):
        assert len(sequence) == matrix.shape[0]
        rng = np.random.default_rng(len(sequence))
        vector = rng.normal(size=1536).astype(np.float32)
        vector /= np.linalg.norm(vector)
        return {
            "embedding": vector,
            "embedding_dim": 1536,
            "go_scores": {"GO:0000001": 0.8, "GO:0000003": 0.4},
            "model_name": f"Fake-{self.namespace}",
            "tensorflow_version": "test",
        }


@pytest.fixture
def env(tmp_path):
    return _build_env(tmp_path)


def test_health_ok_and_request_headers(env):
    with _client(env) as client:
        response = client.get("/health", headers={"X-Request-ID": "req-123"})
        assert response.status_code == 200
        body = response.json()
        assert body["status"] == "ok"
        assert body["services"]["milvus"]["status"] == "ok"
        assert body["services"]["milvus"]["records"] == 9
        assert body["services"]["janusgraph"]["status"] == "ok"
        assert response.headers["X-Request-ID"] == "req-123"
        assert float(response.headers["X-Process-Time-Ms"]) >= 0.0

        predict = client.post("/predict", json={"uniprot_id": "P00001", "top_k": 1})
        assert predict.status_code == 200
        assert predict.headers["X-Request-ID"]
        assert float(predict.headers["X-Process-Time-Ms"]) >= 0.0


def test_health_503_when_milvus_missing(env, tmp_path):
    broken = dataclasses.replace(env, milvus_db=tmp_path / "missing.db")
    with _client(broken) as client:
        response = client.get("/health")
        assert response.status_code == 503
        body = response.json()
        assert body["status"] == "unavailable"
        assert body["services"]["milvus"]["status"] == "unavailable"
        assert body["error"]["code"] == "DEPENDENCY_UNAVAILABLE"


def test_health_503_when_janusgraph_unavailable(env):
    with _client(env, graph=_FakeGraph(status="unavailable")) as client:
        response = client.get("/health")
        assert response.status_code == 503
        assert response.json()["services"]["janusgraph"]["status"] == "unavailable"


def test_predict_valid_protein_uses_fusion_config(env):
    with _client(env) as client:
        response = client.post("/predict", json={"uniprot_id": "p00001", "top_k": 2})
        assert response.status_code == 200
        body = response.json()
        assert body["uniprot_id"] == "P00001"
        assert body["gene_name"] == "GENE1"
        assert body["model_version"] == "ablation-D-graphsage-0.1"
        mf = [item for item in body["go_predictions"] if item["namespace"] == "MF"]
        assert [item["go_id"] for item in mf] == ["GO:0000001", "GO:0000003"]
        assert mf[0]["name"] == "DNA repair"
        assert mf[0]["score"] == pytest.approx(0.9)
        assert {item["namespace"] for item in body["go_predictions"]} == {"MF", "BP", "CC"}
        assert len(body["similar_proteins"]) == 2
        assert all(item["uniprot_id"] != "P00001" for item in body["similar_proteins"])
        assert body["cluster"]["cluster_id"] == 0
        assert body["cluster"]["size"] == 3
        assert body["cluster"]["disease_ratio"] == pytest.approx(0.5)


def test_predict_falls_back_to_structure_only_config(env):
    with _client(env) as client:
        response = client.post("/predict", json={"uniprot_id": "P00002", "top_k": 1})
        assert response.status_code == 200
        body = response.json()
        assert body["model_version"] == "ablation-B-go-head-mlp-0.1"
        assert len(body["go_predictions"]) == 3
        assert body["go_predictions"][0]["score"] == pytest.approx(0.6)
        assert body["cluster"] is None


def test_predict_does_not_mix_primary_and_fallback_namespaces(env):
    _write_predictions(
        env,
        "D",
        "MF",
        [("P00002", "GO:0000003", 0.95, "MF", "train", "ablation-D-graphsage-0.1")],
    )
    with _client(env) as client:
        response = client.post("/predict", json={"uniprot_id": "P00002", "top_k": 5})
        assert response.status_code == 200
        body = response.json()
        assert body["model_version"] == "ablation-D-graphsage-0.1"
        assert [(item["namespace"], item["go_id"]) for item in body["go_predictions"]] == [
            ("MF", "GO:0000003")
        ]


def test_predict_without_predictions_returns_empty_list(env):
    with _client(env) as client:
        response = client.post("/predict", json={"uniprot_id": "P00003", "top_k": 1})
        assert response.status_code == 200
        body = response.json()
        assert body["go_predictions"] == []
        assert body["model_version"] == "served-upload-0.1"
        assert body["cluster"] is None


def test_predict_errors(env):
    with _client(env) as client:
        missing = client.post("/predict", json={"uniprot_id": "P09999"})
        assert missing.status_code == 404
        assert missing.json()["error"]["code"] == "PROTEIN_NOT_FOUND"

        invalid = client.post("/predict", json={"uniprot_id": "bad id!"})
        assert invalid.status_code == 422
        assert invalid.json()["error"]["code"] == "INVALID_UNIPROT_ID"

        short = client.post("/predict", json={"uniprot_id": "ABC"})
        assert short.status_code == 422
        assert short.json()["error"]["code"] == "INVALID_UNIPROT_ID"

        too_small = client.post("/predict", json={"uniprot_id": "P00001", "top_k": 0})
        assert too_small.status_code == 422
        too_large = client.post("/predict", json={"uniprot_id": "P00001", "top_k": 101})
        assert too_large.status_code == 422


def test_predict_503_when_prediction_files_missing(env, tmp_path):
    broken = dataclasses.replace(env, predictions_dir=tmp_path / "no_predictions")
    with _client(broken) as client:
        response = client.post("/predict", json={"uniprot_id": "P00001"})
        assert response.status_code == 503
        assert response.json()["error"]["code"] == "DEPENDENCY_UNAVAILABLE"


def test_neighbors_endpoint(env):
    with _client(env) as client:
        one = client.get("/protein/P00001/neighbors?hops=1&limit=1")
        assert one.status_code == 200
        body = one.json()
        assert body["uniprot_id"] == "P00001"
        assert body["hops"] == 1
        assert body["neighbors"] == [
            {"uniprot_id": "P00002", "gene_name": "GENE2", "score": 999}
        ]
        two = client.get("/protein/p00001/neighbors?hops=2")
        assert two.status_code == 200
        assert two.json()["hops"] == 2

        assert client.get("/protein/P00001/neighbors?hops=3").status_code == 422
        assert client.get("/protein/P00001/neighbors?limit=0").status_code == 422
        unknown = client.get("/protein/P09999/neighbors")
        assert unknown.status_code == 404
        assert unknown.json()["error"]["code"] == "PROTEIN_NOT_FOUND"
        invalid = client.get("/protein/xx/neighbors")
        assert invalid.status_code == 422
        assert invalid.json()["error"]["code"] == "INVALID_UNIPROT_ID"


def test_neighbors_503_when_graph_unavailable(env):
    graph = _FakeGraph(
        error=ApiError(503, "DEPENDENCY_UNAVAILABLE", "JanusGraph is unavailable")
    )
    with _client(env, graph=graph) as client:
        response = client.get("/protein/P00001/neighbors")
        assert response.status_code == 503
        assert response.json()["error"]["code"] == "DEPENDENCY_UNAVAILABLE"


def test_cluster_endpoint(env):
    with _client(env) as client:
        response = client.get("/protein/P00001/cluster")
        assert response.status_code == 200
        body = response.json()
        assert body["uniprot_id"] == "P00001"
        assert body["gene_name"] == "GENE1"
        assert body["cluster"]["cluster_id"] == 0
        assert body["cluster"]["has_disease_gene"] is True
        assert body["cluster"]["degree"] == 2
        assert body["cluster"]["is_abnormal"] is False

        no_cluster = client.get("/protein/P00002/cluster")
        assert no_cluster.status_code == 404
        assert no_cluster.json()["error"]["code"] == "CLUSTER_NOT_FOUND"
        unknown = client.get("/protein/P09999/cluster")
        assert unknown.status_code == 404
        assert unknown.json()["error"]["code"] == "PROTEIN_NOT_FOUND"


def test_go_name_lookup_ignores_typedef_and_uses_fallback(tmp_path):
    obo = tmp_path / "go.obo"
    obo.write_text(
        OBO_TEXT + "\n[Typedef]\nid: part_of\nname: part of\n", encoding="utf-8"
    )
    fallback = tmp_path / "names.parquet"
    pd.DataFrame(
        [{"go_id": "GO:9999999", "go_name": "fallback term"}]
    ).to_parquet(fallback, index=False)
    lookup = GoNameLookup(obo, fallback)
    assert lookup.lookup("GO:0000001") == "DNA repair"
    assert lookup.lookup("part_of") == ""
    assert lookup.lookup("GO:9999999") == "fallback term"


def test_parse_pdb_returns_residues(tmp_path):
    path = tmp_path / "sample.pdb"
    path.write_text(PDB_TEXT, encoding="utf-8")
    result = parse_pdb(path, "UPLOAD", "upload", "sample.pdb")
    assert result.error is None
    assert result.frame["residue_one_letter"].tolist() == ["A", "V", "G"]
    assert result.frame["chain_id"].unique().tolist() == ["A"]

    bad = tmp_path / "bad.pdb"
    bad.write_text("not a structure", encoding="utf-8")
    assert parse_pdb(bad, "UPLOAD", "upload", "bad.pdb").error

    multi = tmp_path / "multi.pdb"
    multi.write_text(
        "\n".join(
            [
                "MODEL        1",
                "ATOM      1  CA  ALA A   1       1.000   0.000   0.000  1.00 10.00           C",
                "HETATM    2  O   HOH A   2       2.000   0.000   0.000  1.00 10.00           O",
                "ENDMDL",
                "MODEL        2",
                "ATOM      3  CA  GLY A   1      50.000   0.000   0.000  1.00 10.00           C",
                "ENDMDL",
                "END",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    model = parse_pdb(multi, "UPLOAD", "upload", "multi.pdb")
    assert model.error is None
    assert model.frame["residue_one_letter"].tolist() == ["A"]
    assert model.frame["ca_x"].tolist() == [pytest.approx(1.0)]


def test_structure_upload_valid_pdb_and_cif(env):
    inference = InferenceService(env, predictor_factory=_FakePredictor)
    with _client(env, inference=inference) as client:
        for filename, text, media in (
            ("sample.pdb", PDB_TEXT, "chemical/x-pdb"),
            ("sample.cif", CIF_TEXT, "chemical/x-cif"),
        ):
            response = client.post(
                "/predict/structure",
                files={"file": (filename, text.encode("utf-8"), media)},
                data={"top_k": "1"},
            )
            assert response.status_code == 200, response.text
            body = response.json()
            assert body["filename"] == filename
            assert body["length"] == 3
            assert body["truncated"] is False
            assert body["model_version"] == "deepfri-gcn-cpu-0.1"
            assert body["stored"] is False
            assert body["uniprot_id"] is None
            assert len(body["go_predictions"]) == 3
            assert {item["namespace"] for item in body["go_predictions"]} == {"MF", "BP", "CC"}
            assert body["go_predictions"][0]["name"] == "DNA repair"
            assert len(body["similar_proteins"]) == 1


def test_structure_upload_truncates_long_sequence(env):
    short = dataclasses.replace(env, max_length=2)
    inference = InferenceService(short, predictor_factory=_FakePredictor)
    with _client(short, inference=inference) as client:
        response = client.post(
            "/predict/structure",
            files={"file": ("sample.pdb", PDB_TEXT.encode("utf-8"), "chemical/x-pdb")},
        )
        assert response.status_code == 200, response.text
        body = response.json()
        assert body["length"] == 2
        assert body["truncated"] is True


def test_structure_upload_store_requires_uniprot_id_and_stores(env):
    inference = InferenceService(env, predictor_factory=_FakePredictor)
    with _client(env, inference=inference) as client:
        missing = client.post(
            "/predict/structure",
            files={"file": ("sample.pdb", PDB_TEXT.encode("utf-8"), "chemical/x-pdb")},
            data={"top_k": "1", "store": "true"},
        )
        assert missing.status_code == 422
        assert missing.json()["error"]["code"] == "INVALID_REQUEST"

        stored = client.post(
            "/predict/structure",
            files={"file": ("sample.pdb", PDB_TEXT.encode("utf-8"), "chemical/x-pdb")},
            data={"top_k": "1", "store": "true", "uniprot_id": "P00099"},
        )
        assert stored.status_code == 200, stored.text
        body = stored.json()
        assert body["stored"] is True
        assert body["uniprot_id"] == "P00099"

        lookup = client.post("/predict", json={"uniprot_id": "P00099", "top_k": 1})
        assert lookup.status_code == 200
        assert lookup.json()["go_predictions"] == []


def test_structure_upload_errors(env, tmp_path):
    inference = InferenceService(env, predictor_factory=_FakePredictor)
    with _client(env, inference=inference) as client:
        empty = client.post(
            "/predict/structure",
            files={"file": ("empty.pdb", b"", "chemical/x-pdb")},
        )
        assert empty.status_code == 422
        assert empty.json()["error"]["code"] == "INVALID_STRUCTURE_FILE"

        wrong_ext = client.post(
            "/predict/structure",
            files={"file": ("sample.txt", b"hello", "text/plain")},
        )
        assert wrong_ext.status_code == 422
        assert wrong_ext.json()["error"]["code"] == "INVALID_STRUCTURE_FILE"

        bad_content = client.post(
            "/predict/structure",
            files={"file": ("bad.cif", b"not a cif file", "chemical/x-cif")},
        )
        assert bad_content.status_code == 422
        assert bad_content.json()["error"]["code"] == "INVALID_STRUCTURE_FILE"

        too_large = client.post(
            "/predict/structure",
            files={"file": ("big.pdb", b"A" * 5000, "chemical/x-pdb")},
        )
        assert too_large.status_code == 413
        assert too_large.json()["error"]["code"] == "FILE_TOO_LARGE"

        bad_top_k = client.post(
            "/predict/structure",
            files={"file": ("sample.pdb", PDB_TEXT.encode("utf-8"), "chemical/x-pdb")},
            data={"top_k": "0"},
        )
        assert bad_top_k.status_code == 422


def test_unexpected_error_returns_500_envelope(env):
    class _BrokenClusters:
        def get(self, uniprot_id):
            raise RuntimeError("boom")

    with _client(
        env, clusters=_BrokenClusters(), raise_server_exceptions=False
    ) as client:
        response = client.get("/protein/P00001/cluster")
        assert response.status_code == 500
        assert response.json()["error"]["code"] == "INTERNAL_ERROR"


def test_openapi_lists_all_endpoints(env):
    with _client(env) as client:
        response = client.get("/openapi.json")
        assert response.status_code == 200
        schema = response.json()
        paths = set(schema["paths"])
        assert {
            "/health",
            "/predict",
            "/predict/structure",
            "/protein/{uniprot_id}/neighbors",
            "/protein/{uniprot_id}/cluster",
        } <= paths
        assert "post" in schema["paths"]["/predict"]
        assert "get" in schema["paths"]["/protein/{uniprot_id}/cluster"]

"""Tests for PPD-12. They use Milvus Lite in a temporary folder."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from vector_db import ProteinVectorStore, load_records
from vector_db.schema import CollectionSettings, ensure_collection, primary_key

DIM = 8


def _write_tables(tmp_path, n=10, version="v1"):
    rng = np.random.default_rng(0)
    rows = []
    for index in range(n):
        uniprot_id = f"P{index:02d}"
        for namespace, model in (("MF", "MF"), ("BP", "BP"), ("CC", "CC")):
            rows.append(
                {
                    "uniprot_id": uniprot_id,
                    "embedding": rng.normal(size=DIM).astype(np.float64),
                    "structure_source": "pdb" if index % 2 else "alphafold",
                    "inference_version": version,
                    "model_name": f"DeepFRI-GCN-{model}",
                }
            )
    embeddings = pd.DataFrame(rows)

    go_rows = []
    for index in range(n):
        uniprot_id = f"P{index:02d}"
        go_rows.append(
            {
                "uniprot_id": uniprot_id,
                "namespace": "MF",
                "go_id": f"GO:{index:07d}",
                "go_name": "molecular function",
                "score": 0.9,
                "model_name": "DeepFRI-GCN-MF",
            }
        )
        go_rows.append(
            {
                "uniprot_id": uniprot_id,
                "namespace": "BP",
                "go_id": f"GO:1{index:06d}",
                "go_name": "biological process",
                "score": 0.5,
                "model_name": "DeepFRI-GCN-BP",
            }
        )
    go_predictions = pd.DataFrame(go_rows)

    proteins = pd.DataFrame(
        {"uniprot_id": [f"P{index:02d}" for index in range(n)], "gene_name": [f"GENE{index}" for index in range(n)]}
    )
    paths = {
        "embeddings": tmp_path / "embeddings",
        "go_predictions": tmp_path / "go_predictions",
        "proteins": tmp_path / "proteins",
    }
    embeddings.to_parquet(paths["embeddings"], index=False)
    go_predictions.to_parquet(paths["go_predictions"], index=False)
    proteins.to_parquet(paths["proteins"], index=False)
    return paths


def _settings(**kwargs):
    values = {"dim": DIM, "max_k": 20}
    values.update(kwargs)
    return CollectionSettings(**values)


def _records(tmp_path, n=10, version="v1"):
    paths = _write_tables(tmp_path, n=n, version=version)
    return load_records(
        paths["embeddings"],
        go_predictions_path=paths["go_predictions"],
        proteins_path=paths["proteins"],
        dim=DIM,
    )


def test_upsert_twice_keeps_the_same_records(tmp_path):
    records = _records(tmp_path)
    assert len(records) == 30
    store = ProteinVectorStore(tmp_path / "milvus.db", _settings())

    first = store.upsert(records)
    assert first == {"records": 30, "inserted": 30, "updated": 0, "skipped": 0}
    assert store.count() == 30

    second = store.upsert(records)
    assert second == {"records": 30, "inserted": 0, "updated": 0, "skipped": 30}
    assert store.count() == 30


def test_upsert_replaces_a_record_with_a_new_version(tmp_path):
    store = ProteinVectorStore(tmp_path / "milvus.db", _settings())
    store.upsert(_records(tmp_path))
    changed = [record for record in _records(tmp_path, version="v2") if record["id"] == "P00:MF"]
    assert len(changed) == 1
    result = store.upsert(changed)
    assert result == {"records": 1, "inserted": 0, "updated": 1, "skipped": 0}
    assert store.count() == 30
    rows = store.get_by_id("P00")
    mf = next(row for row in rows if row["namespace"] == "MF")
    assert mf["inference_version"] == "v2"


def test_search_by_uniprot_returns_itself_first(tmp_path):
    store = ProteinVectorStore(tmp_path / "milvus.db", _settings())
    store.upsert(_records(tmp_path))
    hits = store.search_by_uniprot("P03", k=5)
    assert hits[0]["uniprot_id"] == "P03"
    assert hits[0]["score"] == pytest.approx(1.0, abs=1e-4)
    assert hits[0]["gene_name"] == "GENE3"
    assert len(hits) == 5
    assert all(hit["namespace"] == "MF" for hit in hits)


def test_search_filters_by_namespace(tmp_path):
    store = ProteinVectorStore(tmp_path / "milvus.db", _settings())
    store.upsert(_records(tmp_path))
    hits = store.search_by_uniprot("P02", k=3, namespace="BP")
    assert hits[0]["uniprot_id"] == "P02"
    assert all(hit["namespace"] == "BP" for hit in hits)


def test_reopened_store_can_search(tmp_path):
    path = tmp_path / "milvus.db"
    first = ProteinVectorStore(path, _settings())
    first.upsert(_records(tmp_path, n=3))
    again = ProteinVectorStore(path, _settings())
    assert again.count() == 9
    assert again.search_by_uniprot("P00", k=2)[0]["uniprot_id"] == "P00"


def test_search_by_uniprot_does_not_jump_to_another_namespace(tmp_path):
    store = ProteinVectorStore(tmp_path / "milvus.db", _settings())
    store.upsert(_records(tmp_path, n=2))
    vector = (np.ones(DIM, dtype=np.float32) / np.sqrt(DIM)).tolist()
    store.client.upsert(
        collection_name=store.settings.name,
        data=[
            {
                "id": "P99:BP",
                "uniprot_id": "P99",
                "namespace": "BP",
                "embedding": vector,
                "gene_name": "GENE99",
                "structure_source": "pdb",
                "go_predicted": "",
                "namespace_top": "BP",
                "inference_version": "v1",
                "updated_at": 1,
            }
        ],
    )
    # Default namespace is MF; P99 has no MF record, so this must fail.
    with pytest.raises(KeyError, match="P99:MF is not in the collection"):
        store.search_by_uniprot("P99", k=3)
    hits = store.search_by_uniprot("P99", k=3, namespace="BP")
    assert hits[0]["uniprot_id"] == "P99"
    assert all(hit["namespace"] == "BP" for hit in hits)
    with pytest.raises(ValueError, match="namespace must be one of MF, BP, CC"):
        store.search_by_uniprot("P00", k=3, namespace="XX")
    with pytest.raises(ValueError, match="namespace must be one of MF, BP, CC"):
        store.search_by_vector(vector, k=3, namespace="XX")


def test_empty_collection_returns_empty_list(tmp_path):
    store = ProteinVectorStore(tmp_path / "milvus.db", _settings())
    assert store.count() == 0
    assert store.search_by_vector(np.ones(DIM), k=5) == []
    with pytest.raises(KeyError):
        store.search_by_uniprot("P00", k=5)


def test_k_limit_and_wrong_vector_size_are_reported(tmp_path):
    store = ProteinVectorStore(tmp_path / "milvus.db", _settings(max_k=5))
    store.upsert(_records(tmp_path, n=2))
    with pytest.raises(ValueError, match="k must be between 1 and 5"):
        store.search_by_uniprot("P00", k=6)
    with pytest.raises(ValueError, match="k must be between 1 and 5"):
        store.search_by_vector(np.ones(DIM), k=0)
    with pytest.raises(ValueError, match="query vector has 3 values"):
        store.search_by_vector(np.ones(3), k=1)


def test_get_by_id_returns_metadata(tmp_path):
    store = ProteinVectorStore(tmp_path / "milvus.db", _settings())
    store.upsert(_records(tmp_path, n=2))
    rows = store.get_by_id("P01")
    assert [row["namespace"] for row in rows] == ["BP", "CC", "MF"]
    mf = next(row for row in rows if row["namespace"] == "MF")
    assert mf["gene_name"] == "GENE1"
    assert mf["structure_source"] == "pdb"
    assert mf["namespace_top"] == "MF"
    assert mf["go_predicted"].startswith("GO:0000001:0.9000")
    assert mf["inference_version"] == "v1"
    assert isinstance(mf["updated_at"], int)
    assert store.get_by_id("UNKNOWN") == []


def test_load_records_rejects_a_wrong_dimension(tmp_path):
    paths = _write_tables(tmp_path, n=1)
    with pytest.raises(ValueError, match="expects dim=1536"):
        load_records(paths["embeddings"], dim=1536)


def test_existing_collection_with_other_dimension_is_a_clear_error(tmp_path):
    store = ProteinVectorStore(tmp_path / "milvus.db", _settings())
    assert store.created is True
    with pytest.raises(ValueError, match="has dim=8, but the config asks for dim=16"):
        ensure_collection(store.client, _settings(dim=16))
    # A second open with the same size keeps the data and the collection.
    again = ProteinVectorStore(tmp_path / "milvus.db", _settings())
    assert again.created is False
    assert primary_key("P00", "MF") == "P00:MF"

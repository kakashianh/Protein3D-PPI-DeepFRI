"""Load the PPD-11 tables, upsert them into Milvus and query top-k neighbours."""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
from pymilvus import MilvusClient

from .schema import (
    EMBEDDING_FIELD,
    METADATA_FIELDS,
    NAMESPACES,
    PRIMARY_KEY,
    CollectionSettings,
    ensure_collection,
    primary_key,
)

UPSERT_BATCH_SIZE = 500
RESULT_FIELDS = ["uniprot_id", "namespace", "gene_name", "structure_source"]


def namespace_from_model(model_name: str) -> str:
    """``DeepFRI-GCN-MF`` -> ``MF``."""

    return str(model_name).rsplit("-", 1)[-1].upper()


def check_namespace(namespace: str | None) -> str | None:
    """Upper-case and validate a namespace (``None`` stays ``None``)."""

    if namespace is None:
        return None
    value = str(namespace).upper()
    if value not in NAMESPACES:
        raise ValueError(f"namespace must be one of {', '.join(NAMESPACES)}, got {namespace!r}")
    return value


def normalize_vector(vector) -> np.ndarray:
    """L2-normalise one embedding; raise a clear error for a bad size."""

    array = np.asarray(vector, dtype=np.float32).ravel()
    if array.size == 0 or not np.isfinite(array).all():
        raise ValueError("embedding must have finite values")
    norm = float(np.linalg.norm(array))
    if norm == 0.0:
        raise ValueError("embedding must not be the zero vector")
    return array / norm


def _read_parquet(path: Path, columns: list[str] | None = None):
    path = Path(path)
    if path.is_dir():
        return pq.ParquetDataset(path).read(columns=columns).to_pandas()
    return pq.read_table(path, columns=columns).to_pandas()


def _go_strings(go_predictions, top_k: int = 10):
    """Map uniprot_id -> (go_predicted, namespace_top)."""

    if go_predictions.empty:
        return {}
    frame = go_predictions.sort_values("score", ascending=False)
    top_namespace = frame.groupby("uniprot_id", sort=False)["namespace"].first()
    result: dict[str, tuple[str, str]] = {}
    for uniprot_id, group in frame.groupby("uniprot_id", sort=False):
        parts = []
        for _, rows in group.groupby("namespace", sort=False):
            for row in rows.head(top_k).itertuples(index=False):
                parts.append(f"{row.go_id}:{float(row.score):.4f}")
        result[str(uniprot_id)] = (
            ",".join(parts)[:1024],
            str(top_namespace.get(uniprot_id, "")),
        )
    return result


def load_records(
    embeddings_path: Path,
    go_predictions_path: Path | None = None,
    proteins_path: Path | None = None,
    go_top_k: int = 10,
    dim: int | None = None,
    now: int | None = None,
) -> list[dict]:
    """Build the Milvus records from the PPD-11 output and the PPD-6 proteins."""

    embeddings = _read_parquet(
        embeddings_path,
        [
            "uniprot_id",
            "embedding",
            "structure_source",
            "inference_version",
            "model_name",
        ],
    )
    names = {}
    if proteins_path is not None and Path(proteins_path).exists():
        proteins = _read_parquet(proteins_path, ["uniprot_id", "gene_name"])
        names = {
            str(row.uniprot_id): (str(row.gene_name) if row.gene_name is not None else "")
            for row in proteins.itertuples(index=False)
        }
    go_map = {}
    if go_predictions_path is not None and Path(go_predictions_path).exists():
        go_map = _go_strings(_read_parquet(go_predictions_path), go_top_k)

    stamp = int(time.time()) if now is None else int(now)
    records = []
    for row in embeddings.itertuples(index=False):
        namespace = namespace_from_model(row.model_name)
        vector = normalize_vector(row.embedding)
        if dim is not None and vector.size != dim:
            raise ValueError(
                f"embedding for {row.uniprot_id} has {vector.size} values, "
                f"but the collection expects dim={dim}."
            )
        go_predicted, namespace_top = go_map.get(str(row.uniprot_id), ("", namespace))
        records.append(
            {
                PRIMARY_KEY: primary_key(str(row.uniprot_id), namespace),
                "uniprot_id": str(row.uniprot_id),
                "namespace": namespace,
                EMBEDDING_FIELD: vector.tolist(),
                "gene_name": names.get(str(row.uniprot_id), "")[:64],
                "structure_source": str(row.structure_source),
                "go_predicted": go_predicted,
                "namespace_top": namespace_top,
                "inference_version": str(row.inference_version)[:64],
                "updated_at": stamp,
            }
        )
    return records


def existing_versions(client: MilvusClient, name: str, ids: list[str]) -> dict[str, str]:
    """inference_version of the records that are already stored."""

    found: dict[str, str] = {}
    for start in range(0, len(ids), UPSERT_BATCH_SIZE):
        batch = ids[start : start + UPSERT_BATCH_SIZE]
        quoted = ", ".join(json.dumps(value) for value in batch)
        rows = client.query(
            collection_name=name,
            filter=f"{PRIMARY_KEY} in [{quoted}]",
            output_fields=[PRIMARY_KEY, "inference_version"],
        )
        for row in rows:
            found[str(row[PRIMARY_KEY])] = str(row.get("inference_version", ""))
    return found


def upsert_records(
    client: MilvusClient,
    records: list[dict],
    settings: CollectionSettings,
    batch_size: int = UPSERT_BATCH_SIZE,
) -> dict:
    """Upsert records whose ``inference_version`` changed.

    Same-version records are skipped, so a second run changes nothing.
    Returns counts of inserted, updated and skipped records.
    """

    ids = [record[PRIMARY_KEY] for record in records]
    known = existing_versions(client, settings.name, ids) if ids else {}
    todo = []
    inserted = updated = 0
    for record in records:
        old = known.get(record[PRIMARY_KEY])
        if old is None:
            inserted += 1
            todo.append(record)
        elif old != record["inference_version"]:
            updated += 1
            todo.append(record)
    for start in range(0, len(todo), batch_size):
        client.upsert(collection_name=settings.name, data=todo[start : start + batch_size])
    return {
        "records": len(records),
        "inserted": inserted,
        "updated": updated,
        "skipped": len(records) - len(todo),
    }


class ProteinVectorStore:
    """Small wrapper around ``MilvusClient`` with the checks of the plan."""

    def __init__(self, db_path: Path | str, settings: CollectionSettings | None = None):
        self.db_path = Path(db_path)
        self.settings = settings or CollectionSettings()
        self.db_path.parent.mkdir(parents=True, exist_ok=True)
        self.client = MilvusClient(uri=str(self.db_path))
        self.created = ensure_collection(self.client, self.settings)

    def count(self) -> int:
        result = self.client.query(
            collection_name=self.settings.name, filter="", output_fields=["count(*)"]
        )
        return int(result[0]["count(*)"]) if result else 0

    def upsert(self, records: list[dict]) -> dict:
        return upsert_records(self.client, records, self.settings)

    def _check_k(self, k: int) -> int:
        if k < 1 or k > self.settings.max_k:
            raise ValueError(f"k must be between 1 and {self.settings.max_k}, got {k}")
        return int(k)

    def _check_vector(self, vector) -> list[float]:
        array = np.asarray(vector, dtype=np.float32).ravel()
        if array.size != self.settings.dim:
            raise ValueError(
                f"query vector has {array.size} values, "
                f"but the collection expects dim={self.settings.dim}."
            )
        return normalize_vector(array).tolist()

    def search_by_vector(
        self, vector, k: int = 10, namespace: str | None = None
    ) -> list[dict]:
        """Top-k proteins closest to ``vector`` (cosine similarity)."""

        k = self._check_k(k)
        query = self._check_vector(vector)
        namespace = check_namespace(namespace)
        if self.count() == 0:
            return []
        search_params = {"metric_type": self.settings.metric, "params": {}}
        if self.settings.index_type.upper() == "HNSW":
            search_params["params"] = {"ef": self.settings.search_ef}
        filter_expr = f'namespace == "{namespace}"' if namespace else None
        results = self.client.search(
            collection_name=self.settings.name,
            data=[query],
            limit=k,
            filter=filter_expr,
            output_fields=RESULT_FIELDS,
            search_params=search_params,
        )
        hits = []
        for hit in results[0] if results else []:
            entity = hit.get("entity") or {}
            hits.append(
                {
                    "uniprot_id": entity.get("uniprot_id"),
                    "score": float(hit.get("distance", 0.0)),
                    "gene_name": entity.get("gene_name", ""),
                    "namespace": entity.get("namespace"),
                    "structure_source": entity.get("structure_source", ""),
                }
            )
        return hits

    def get_by_id(self, uniprot_id: str) -> list[dict]:
        """Metadata of every stored embedding of ``uniprot_id``."""

        rows = self.client.query(
            collection_name=self.settings.name,
            filter=f'uniprot_id == "{uniprot_id}"',
            output_fields=list(METADATA_FIELDS),
        )
        return sorted(
            ({field: row.get(field) for field in METADATA_FIELDS} for row in rows),
            key=lambda row: str(row["namespace"]),
        )

    def search_by_uniprot(
        self, uniprot_id: str, k: int = 10, namespace: str | None = None
    ) -> list[dict]:
        """Top-k neighbours of a stored protein. The protein itself comes first.

        Without ``namespace`` the MF embedding is used. If that record is
        missing, raise ``KeyError``; never fall back to another namespace.
        """

        k = self._check_k(k)
        target = check_namespace(namespace) or "MF"
        rows = self.client.get(
            collection_name=self.settings.name,
            ids=[primary_key(uniprot_id, target)],
        )
        rows = [row for row in rows if row.get(EMBEDDING_FIELD) is not None]
        if not rows:
            raise KeyError(f"{uniprot_id}:{target} is not in the collection")
        return self.search_by_vector(rows[0][EMBEDDING_FIELD], k, namespace=target)

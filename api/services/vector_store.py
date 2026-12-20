"""Milvus Lite access for protein metadata and similarity search."""

from __future__ import annotations

import threading

from ..config import Settings
from ..errors import ApiError


class VectorStoreService:
    """Lazy wrapper around the PPD-12 ``ProteinVectorStore`` (Milvus Lite)."""

    def __init__(self, settings: Settings):
        self.settings = settings
        self._store = None
        self._lock = threading.Lock()

    def _store_or_raise(self):
        if self._store is None:
            path = self.settings.milvus_db
            if not path.exists():
                raise ApiError(
                    503,
                    "DEPENDENCY_UNAVAILABLE",
                    f"Milvus database not found at {path}",
                )
            try:
                from vector_db import ProteinVectorStore
                from vector_db.schema import CollectionSettings

                self._store = ProteinVectorStore(path, CollectionSettings())
            except Exception as exc:  # noqa: BLE001 - map any Milvus startup error to 503
                raise ApiError(
                    503, "DEPENDENCY_UNAVAILABLE", f"Milvus is unavailable: {exc}"
                ) from exc
        return self._store

    def health(self) -> dict:
        try:
            with self._lock:
                store = self._store_or_raise()
                count = int(store.count())
                collection = store.settings.name
            return {"status": "ok", "collection": collection, "records": count}
        except ApiError as exc:
            return {"status": "unavailable", "message": exc.message}
        except Exception as exc:  # noqa: BLE001 - health reports instead of raising
            return {"status": "unavailable", "message": str(exc)}

    def get_by_id(self, uniprot_id: str) -> list[dict]:
        with self._lock:
            store = self._store_or_raise()
            try:
                return store.get_by_id(uniprot_id)
            except Exception as exc:  # noqa: BLE001
                raise ApiError(
                    503, "DEPENDENCY_UNAVAILABLE", f"Milvus query failed: {exc}"
                ) from exc

    def search_similar(self, uniprot_id: str, top_k: int) -> list[dict]:
        """Top-k proteins closest to ``uniprot_id`` (MF embedding), without itself."""

        with self._lock:
            store = self._store_or_raise()
            try:
                limit = min(int(top_k) + 1, int(store.settings.max_k))
                hits = store.search_by_uniprot(uniprot_id, k=limit, namespace="MF")
            except KeyError as exc:
                raise ApiError(
                    404,
                    "PROTEIN_NOT_FOUND",
                    f"Protein {uniprot_id} has no embedding in Milvus",
                ) from exc
            except Exception as exc:  # noqa: BLE001
                raise ApiError(
                    503, "DEPENDENCY_UNAVAILABLE", f"Milvus search failed: {exc}"
                ) from exc
        return [hit for hit in hits if str(hit.get("uniprot_id")) != uniprot_id][:top_k]

    def search_by_vector(self, vector, top_k: int, namespace: str = "MF") -> list[dict]:
        with self._lock:
            store = self._store_or_raise()
            try:
                return store.search_by_vector(vector, k=top_k, namespace=namespace)
            except Exception as exc:  # noqa: BLE001
                raise ApiError(
                    503, "DEPENDENCY_UNAVAILABLE", f"Milvus search failed: {exc}"
                ) from exc

    def upsert_records(self, records: list[dict]) -> dict:
        with self._lock:
            store = self._store_or_raise()
            try:
                return store.upsert(records)
            except Exception as exc:  # noqa: BLE001
                raise ApiError(
                    503, "DEPENDENCY_UNAVAILABLE", f"Milvus upsert failed: {exc}"
                ) from exc

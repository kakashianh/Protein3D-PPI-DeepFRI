"""PPD-12: Milvus Lite vector store for DeepFRI protein embeddings."""

from .schema import DEFAULT_DIM, DEFAULT_METRIC, CollectionSettings, ensure_collection
from .store import (
    ProteinVectorStore,
    load_records,
    normalize_vector,
    upsert_records,
)

__all__ = [
    "CollectionSettings",
    "DEFAULT_DIM",
    "DEFAULT_METRIC",
    "ProteinVectorStore",
    "ensure_collection",
    "load_records",
    "normalize_vector",
    "upsert_records",
]

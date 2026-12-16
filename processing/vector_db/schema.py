"""Milvus collection schema and index for the PPD-12 protein embeddings.

One record per (uniprot_id, namespace). PPD-11 writes three embeddings per
protein (one from each DeepFRI model: MF, BP, CC) and they live in different
spaces, so the primary key is ``<uniprot_id>:<namespace>``.
"""

from __future__ import annotations

from dataclasses import dataclass

from pymilvus import DataType, MilvusClient

COLLECTION_NAME = "protein_embeddings"
DEFAULT_DIM = 1536
DEFAULT_METRIC = "COSINE"
DEFAULT_INDEX_TYPE = "HNSW"
DEFAULT_HNSW_M = 16
DEFAULT_EF_CONSTRUCTION = 200
DEFAULT_SEARCH_EF = 64
DEFAULT_MAX_K = 100
NAMESPACES = ("MF", "BP", "CC")

# Field names, shared by the schema, the upsert and the query code.
PRIMARY_KEY = "id"
EMBEDDING_FIELD = "embedding"
METADATA_FIELDS = (
    "uniprot_id",
    "namespace",
    "gene_name",
    "structure_source",
    "go_predicted",
    "namespace_top",
    "inference_version",
    "updated_at",
)


@dataclass
class CollectionSettings:
    """Collection name, vector size and index parameters."""

    name: str = COLLECTION_NAME
    dim: int = DEFAULT_DIM
    metric: str = DEFAULT_METRIC
    index_type: str = DEFAULT_INDEX_TYPE
    hnsw_m: int = DEFAULT_HNSW_M
    ef_construction: int = DEFAULT_EF_CONSTRUCTION
    search_ef: int = DEFAULT_SEARCH_EF
    max_k: int = DEFAULT_MAX_K


def primary_key(uniprot_id: str, namespace: str) -> str:
    """Key of one embedding: the UniProt ID and the model namespace."""

    return f"{uniprot_id}:{namespace}"


def build_schema(dim: int = DEFAULT_DIM):
    """Return a Milvus schema with the metadata fields of the plan."""

    schema = MilvusClient.create_schema(auto_id=False, enable_dynamic_field=False)
    schema.add_field(PRIMARY_KEY, DataType.VARCHAR, is_primary=True, max_length=32)
    schema.add_field("uniprot_id", DataType.VARCHAR, max_length=16)
    schema.add_field("namespace", DataType.VARCHAR, max_length=4)
    schema.add_field(EMBEDDING_FIELD, DataType.FLOAT_VECTOR, dim=dim)
    schema.add_field("gene_name", DataType.VARCHAR, max_length=64)
    schema.add_field("structure_source", DataType.VARCHAR, max_length=16)
    schema.add_field("go_predicted", DataType.VARCHAR, max_length=1024)
    schema.add_field("namespace_top", DataType.VARCHAR, max_length=16)
    schema.add_field("inference_version", DataType.VARCHAR, max_length=64)
    schema.add_field("updated_at", DataType.INT64)
    return schema


def build_index_params(settings: CollectionSettings):
    """HNSW index with COSINE metric, as recorded in ``vector_db/config.yaml``."""

    index = MilvusClient.prepare_index_params()
    params = {}
    if settings.index_type.upper() == "HNSW":
        params = {"M": settings.hnsw_m, "efConstruction": settings.ef_construction}
    index.add_index(
        field_name=EMBEDDING_FIELD,
        index_type=settings.index_type,
        metric_type=settings.metric,
        params=params,
    )
    return index


def existing_dim(client: MilvusClient, name: str) -> int | None:
    """Vector size of an existing collection, or ``None`` if it is missing."""

    try:
        info = client.describe_collection(name)
    except Exception:
        return None
    for field in info.get("fields", []):
        if field.get("name") == EMBEDDING_FIELD:
            return int((field.get("params") or {}).get("dim"))
    return None


def ensure_collection(client: MilvusClient, settings: CollectionSettings) -> bool:
    """Create the collection and index when missing. Never drops old data.

    Returns ``True`` when the collection was created, ``False`` when it
    already existed. Raises ``ValueError`` when its vector size differs from
    the configured one.
    """

    if client.has_collection(settings.name):
        dim = existing_dim(client, settings.name)
        if dim is not None and dim != settings.dim:
            raise ValueError(
                f"collection '{settings.name}' has dim={dim}, but the config asks for "
                f"dim={settings.dim}. Use another collection or recompute the embeddings."
            )
        # A reopened collection starts released; load it so query/search work.
        client.load_collection(settings.name)
        return False
    client.create_collection(
        collection_name=settings.name,
        schema=build_schema(settings.dim),
        index_params=build_index_params(settings),
    )
    return True

"""Protein endpoints: PPI neighbors and Leiden cluster."""

from __future__ import annotations

from fastapi import APIRouter, Depends, Query

from ..config import Settings, get_settings
from ..deps import get_cluster_service, get_graph_service, get_vector_service
from ..errors import ApiError
from ..models.schemas import (
    ClusterInfo,
    ClusterResponse,
    Neighbor,
    NeighborsResponse,
)
from ..services.clusters import ClusterService
from ..services.graph import GraphService
from ..services.vector_store import VectorStoreService
from ..validation import normalize_uniprot_id

router = APIRouter(tags=["protein"])


@router.get(
    "/protein/{uniprot_id}/neighbors",
    response_model=NeighborsResponse,
    summary="Query 1-hop or 2-hop PPI neighbors",
    description="Uses PPD-14 neighbors_1 / neighbors_2 on JanusGraph, sorted by STRING score.",
    responses={
        404: {"description": "PROTEIN_NOT_FOUND"},
        422: {"description": "INVALID_UNIPROT_ID or INVALID_REQUEST"},
        503: {"description": "DEPENDENCY_UNAVAILABLE"},
    },
)
def protein_neighbors(
    uniprot_id: str,
    hops: int = Query(1, ge=1, le=2),
    limit: int = Query(20, ge=1, le=100),
    settings: Settings = Depends(get_settings),
    vectors: VectorStoreService = Depends(get_vector_service),
    graph: GraphService = Depends(get_graph_service),
) -> NeighborsResponse:
    uid = normalize_uniprot_id(uniprot_id)
    if limit > settings.max_neighbors:
        raise ApiError(
            422,
            "INVALID_REQUEST",
            f"limit must be between 1 and {settings.max_neighbors}",
        )
    if not vectors.get_by_id(uid):
        raise ApiError(404, "PROTEIN_NOT_FOUND", f"Protein {uid} was not found")
    rows = graph.neighbors(uid, hops, limit)
    return NeighborsResponse(
        uniprot_id=uid,
        hops=hops,
        neighbors=[Neighbor(**row) for row in rows],
    )


@router.get(
    "/protein/{uniprot_id}/cluster",
    response_model=ClusterResponse,
    summary="Query the Leiden cluster and statistics of a protein",
    description="Reads the PPD-17 clusters.parquet and cluster_stats.parquet tables.",
    responses={
        404: {"description": "PROTEIN_NOT_FOUND or CLUSTER_NOT_FOUND"},
        422: {"description": "INVALID_UNIPROT_ID"},
        503: {"description": "DEPENDENCY_UNAVAILABLE"},
    },
)
def protein_cluster(
    uniprot_id: str,
    vectors: VectorStoreService = Depends(get_vector_service),
    clusters: ClusterService = Depends(get_cluster_service),
) -> ClusterResponse:
    uid = normalize_uniprot_id(uniprot_id)
    rows = vectors.get_by_id(uid)
    if not rows:
        raise ApiError(404, "PROTEIN_NOT_FOUND", f"Protein {uid} was not found")
    gene_name = next(
        (str(row.get("gene_name") or "") for row in rows if row.get("gene_name")), ""
    )
    cluster = clusters.get(uid)
    if cluster is None:
        raise ApiError(
            404,
            "CLUSTER_NOT_FOUND",
            f"Protein {uid} is not in the PPI graph cluster table",
        )
    return ClusterResponse(
        uniprot_id=uid, gene_name=gene_name, cluster=ClusterInfo(**cluster)
    )

"""Pydantic request and response schemas (also used by OpenAPI docs)."""

from __future__ import annotations

from pydantic import BaseModel, Field


class PredictRequest(BaseModel):
    uniprot_id: str = Field(
        description="UniProt accession, for example P04637.", examples=["P04637"]
    )
    top_k: int = Field(
        default=10,
        ge=1,
        le=100,
        description="Number of similar proteins and GO terms per namespace (1-100).",
    )


class GoPrediction(BaseModel):
    go_id: str
    name: str
    namespace: str
    score: float


class SimilarProtein(BaseModel):
    uniprot_id: str
    gene_name: str
    score: float


class ClusterInfo(BaseModel):
    cluster_id: int
    size: int
    density: float
    n_disease_genes: int
    disease_ratio: float
    top_go_terms: str
    is_abnormal: bool
    reason: str
    has_disease_gene: bool
    degree: int


class PredictResponse(BaseModel):
    uniprot_id: str
    gene_name: str
    go_predictions: list[GoPrediction]
    similar_proteins: list[SimilarProtein]
    cluster: ClusterInfo | None
    model_version: str


class StructurePredictResponse(BaseModel):
    uniprot_id: str | None
    filename: str
    length: int
    truncated: bool
    go_predictions: list[GoPrediction]
    similar_proteins: list[SimilarProtein]
    model_version: str
    stored: bool


class Neighbor(BaseModel):
    uniprot_id: str
    gene_name: str
    score: int


class NeighborsResponse(BaseModel):
    uniprot_id: str
    hops: int
    neighbors: list[Neighbor]


class ClusterResponse(BaseModel):
    uniprot_id: str
    gene_name: str
    cluster: ClusterInfo


class ServiceStatus(BaseModel):
    status: str
    message: str | None = None
    collection: str | None = None
    records: int | None = None
    proteins: int | None = None


class ErrorBody(BaseModel):
    code: str
    message: str


class HealthResponse(BaseModel):
    status: str
    services: dict[str, ServiceStatus]
    error: ErrorBody | None = None

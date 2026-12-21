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


class ToxicityRequest(BaseModel):
    sequence: str = Field(
        ...,
        min_length=1,
        max_length=2000,
        description="Protein sequence using the 20 standard amino acids.",
        examples=["MKVLAAGIVGLNLGGK"],
    )


class ToxicityResponse(BaseModel):
    sequence_length: int
    probability: float
    threshold: float
    is_toxic: bool
    label: str
    model_version: str


class DTIRequest(BaseModel):
    smiles: str = Field(
        ...,
        min_length=1,
        max_length=1000,
        description="Drug SMILES, for example the aspirin string.",
        examples=["CC(=O)Oc1ccccc1C(=O)O"],
    )
    sequence: str = Field(
        ...,
        min_length=1,
        max_length=2000,
        description="Target protein sequence using the 20 standard amino acids.",
        examples=["MKVLAAGIVGLNLGGK"],
    )


class DTIResponse(BaseModel):
    smiles: str
    sequence_length: int
    pkd: float
    active: bool
    threshold: float
    model_version: str


class DrugScreenRequest(BaseModel):
    drugs: list[str] | None = Field(
        default=None,
        description=(
            "Drug names from screening.drugs in therapeutics/config.yaml. "
            "Default: all configured drugs (cut by limit)."
        ),
    )
    limit: int = Field(
        default=3,
        ge=1,
        le=20,
        description="Screen only the first N selected drugs; docking takes about 55 s per drug.",
    )
    refresh: bool = Field(
        default=False,
        description="Re-prepare the receptor and ligand PDBQT files before docking.",
    )


class FailedDrug(BaseModel):
    drug: str
    error: str


class ScreenHit(BaseModel):
    rank: int
    drug_name: str
    affinity_kcal_mol: float
    pose_file: str


class DrugScreenResponse(BaseModel):
    target_uniprot: str
    target_name: str
    box_center: list[float]
    box_size: list[float]
    n_drugs_requested: int
    n_drugs_docked: int
    failed: list[FailedDrug]
    duration_seconds: float
    results: list[ScreenHit]

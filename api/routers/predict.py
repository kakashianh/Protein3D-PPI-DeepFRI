"""Prediction endpoints: by UniProt ID and by uploaded structure file."""

from __future__ import annotations

from fastapi import APIRouter, Depends, File, Form, UploadFile

from ..config import Settings, get_settings
from ..deps import (
    get_cluster_service,
    get_inference_service,
    get_prediction_service,
    get_vector_service,
)
from ..errors import ApiError
from ..models.schemas import (
    ClusterInfo,
    GoPrediction,
    PredictRequest,
    PredictResponse,
    SimilarProtein,
    StructurePredictResponse,
)
from ..services.clusters import ClusterService
from ..services.inference import InferenceService
from ..services.predictions import PredictionService
from ..services.vector_store import VectorStoreService
from ..validation import normalize_uniprot_id

router = APIRouter(tags=["predict"])


@router.post(
    "/predict",
    response_model=PredictResponse,
    summary="Predict GO terms, similar proteins and cluster for a UniProt ID",
    description=(
        "Returns GO predictions from PPD-19 config D (fusion), or config B "
        "(structure-only) for proteins outside the PPI graph, plus top-k "
        "similar proteins from Milvus and the Leiden cluster from PPD-17."
    ),
    responses={
        404: {"description": "PROTEIN_NOT_FOUND"},
        422: {"description": "INVALID_UNIPROT_ID or INVALID_REQUEST"},
        503: {"description": "DEPENDENCY_UNAVAILABLE"},
    },
)
def predict_by_id(
    payload: PredictRequest,
    settings: Settings = Depends(get_settings),
    vectors: VectorStoreService = Depends(get_vector_service),
    predictions: PredictionService = Depends(get_prediction_service),
    clusters: ClusterService = Depends(get_cluster_service),
) -> PredictResponse:
    uid = normalize_uniprot_id(payload.uniprot_id)
    if payload.top_k > settings.max_top_k:
        raise ApiError(
            422,
            "INVALID_REQUEST",
            f"top_k must be between 1 and {settings.max_top_k}",
        )
    rows = vectors.get_by_id(uid)
    if not rows:
        raise ApiError(404, "PROTEIN_NOT_FOUND", f"Protein {uid} was not found")
    gene_name = next(
        (str(row.get("gene_name") or "") for row in rows if row.get("gene_name")), ""
    )
    go_predictions, model_version = predictions.for_protein(uid, payload.top_k)
    similar = vectors.search_similar(uid, payload.top_k)
    cluster = clusters.get(uid)
    return PredictResponse(
        uniprot_id=uid,
        gene_name=gene_name,
        go_predictions=[GoPrediction(**item) for item in go_predictions],
        similar_proteins=[
            SimilarProtein(
                uniprot_id=str(hit["uniprot_id"]),
                gene_name=str(hit.get("gene_name") or ""),
                score=round(float(hit.get("score", 0.0)), 6),
            )
            for hit in similar
        ],
        cluster=ClusterInfo(**cluster) if cluster else None,
        model_version=model_version
        or str(rows[0].get("inference_version") or "unknown"),
    )


@router.post(
    "/predict/structure",
    response_model=StructurePredictResponse,
    summary="Predict GO terms from an uploaded .pdb / .cif structure",
    description=(
        "Parses one chain, builds the 10 A C-alpha contact map (PPD-7/PPD-8) "
        "and runs the PPD-10 DeepFRI models (MF, BP, CC). The result is not "
        "written to Milvus unless store=true (then uniprot_id is required)."
    ),
    responses={
        413: {"description": "FILE_TOO_LARGE"},
        422: {"description": "INVALID_STRUCTURE_FILE or INVALID_REQUEST"},
        503: {"description": "DEPENDENCY_UNAVAILABLE"},
    },
)
def predict_structure(
    file: UploadFile = File(..., description="Structure file (.pdb, .cif, .mmcif)"),
    top_k: int = Form(10, ge=1, le=100),
    store: bool = Form(False),
    uniprot_id: str | None = Form(None),
    settings: Settings = Depends(get_settings),
    inference: InferenceService = Depends(get_inference_service),
    vectors: VectorStoreService = Depends(get_vector_service),
) -> StructurePredictResponse:
    if top_k > settings.max_top_k:
        raise ApiError(
            422,
            "INVALID_REQUEST",
            f"top_k must be between 1 and {settings.max_top_k}",
        )
    filename = file.filename or ""
    content = file.file.read(settings.max_upload_bytes + 1)
    if len(content) > settings.max_upload_bytes:
        raise ApiError(
            413,
            "FILE_TOO_LARGE",
            f"File exceeds the {settings.max_upload_bytes} byte limit",
        )
    result = inference.predict_structure(
        filename,
        content,
        top_k,
        vectors,
        store=store,
        uniprot_id=uniprot_id,
    )
    return StructurePredictResponse(**result)

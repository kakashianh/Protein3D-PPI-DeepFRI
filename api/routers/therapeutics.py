"""PPD-22 therapeutics endpoints: toxicity, DTI and drug screening."""

from __future__ import annotations

from fastapi import APIRouter, Depends

from ..deps import get_therapeutics_service
from ..models.schemas import (
    DrugScreenRequest,
    DrugScreenResponse,
    DTIRequest,
    DTIResponse,
    ToxicityRequest,
    ToxicityResponse,
)
from ..services.therapeutics import TherapeuticsService

router = APIRouter(tags=["therapeutics"])


@router.post(
    "/predict/toxicity",
    response_model=ToxicityResponse,
    summary="Predict protein toxicity from a sequence",
    description=(
        "Encodes the sequence with ESM-2 8M (mean-pooled) and scores it with the "
        "PPD-22 toxicity MLP (UniProt KW-0800 labels). Accepts the 20 standard amino acids."
    ),
    responses={
        422: {"description": "INVALID_SEQUENCE or INVALID_REQUEST"},
        503: {"description": "DEPENDENCY_UNAVAILABLE"},
    },
)
def predict_toxicity(
    payload: ToxicityRequest,
    service: TherapeuticsService = Depends(get_therapeutics_service),
) -> ToxicityResponse:
    return ToxicityResponse(**service.predict_toxicity(payload.sequence))


@router.post(
    "/predict/dti",
    response_model=DTIResponse,
    summary="Predict drug-target interaction affinity (pKd)",
    description=(
        "Combines an ESM-2 8M protein embedding with a Morgan fingerprint (RDKit) and "
        "scores the pair with the PPD-22 DTI MLP trained on Davis (pKd = 9 - log10(Kd nM)). "
        "active=true when pKd >= threshold (default 7.0, Kd <= 100 nM)."
    ),
    responses={
        422: {"description": "INVALID_SEQUENCE, INVALID_SMILES or INVALID_REQUEST"},
        503: {"description": "DEPENDENCY_UNAVAILABLE"},
    },
)
def predict_dti(
    payload: DTIRequest,
    service: TherapeuticsService = Depends(get_therapeutics_service),
) -> DTIResponse:
    return DTIResponse(**service.predict_dti(payload.smiles, payload.sequence))


@router.post(
    "/drugs/screen",
    response_model=DrugScreenResponse,
    summary="Dock and rank a small drug library on the configured target",
    description=(
        "Runs the PPD-22 AutoDock Vina pipeline (AlphaFold receptor, Open Babel PDBQT, "
        "Vina exhaustiveness 8) for the selected drugs from therapeutics/config.yaml. "
        "This is slow: about 55 seconds per ligand on 4 CPU cores."
    ),
    responses={
        422: {"description": "INVALID_REQUEST"},
        503: {"description": "DEPENDENCY_UNAVAILABLE"},
    },
)
def screen_drugs(
    payload: DrugScreenRequest,
    service: TherapeuticsService = Depends(get_therapeutics_service),
) -> DrugScreenResponse:
    return DrugScreenResponse(
        **service.screen_drugs(
            drugs=payload.drugs,
            limit=payload.limit,
            refresh=payload.refresh,
        )
    )

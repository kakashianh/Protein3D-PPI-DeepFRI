"""Health endpoint (Milvus Lite and JanusGraph status)."""

from __future__ import annotations

from fastapi import APIRouter, Depends
from fastapi.responses import JSONResponse

from ..deps import get_graph_service, get_vector_service
from ..models.schemas import HealthResponse
from ..services.graph import GraphService
from ..services.vector_store import VectorStoreService

router = APIRouter(tags=["health"])


@router.get(
    "/health",
    response_model=HealthResponse,
    summary="Check the API and its dependencies",
    description=(
        "Returns 200 when Milvus Lite and JanusGraph are reachable. "
        "Returns 503 with code DEPENDENCY_UNAVAILABLE otherwise."
    ),
    responses={503: {"description": "DEPENDENCY_UNAVAILABLE"}},
)
def health(
    vectors: VectorStoreService = Depends(get_vector_service),
    graph: GraphService = Depends(get_graph_service),
):
    services = {"milvus": vectors.health(), "janusgraph": graph.health()}
    ok = all(item.get("status") == "ok" for item in services.values())
    payload = {"status": "ok" if ok else "unavailable", "services": services}
    if not ok:
        payload["error"] = {
            "code": "DEPENDENCY_UNAVAILABLE",
            "message": "One or more dependencies are unavailable",
        }
        return JSONResponse(status_code=503, content=payload)
    return payload

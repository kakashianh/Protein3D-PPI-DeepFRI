"""PPD-20 FastAPI application entry point."""

from __future__ import annotations

import logging
import time
import uuid
from contextlib import asynccontextmanager

from fastapi import FastAPI, Request
from fastapi.exceptions import RequestValidationError
from fastapi.responses import JSONResponse
from starlette.exceptions import HTTPException as StarletteHTTPException

from .config import get_settings
from .deps import warm_services
from .errors import ApiError
from .routers import health, predict, protein, therapeutics

logger = logging.getLogger("api")

DESCRIPTION = (
    "Protein3D-PPI-DeepFRI serving API (PPD-20).\n\n"
    "- `POST /predict`: GO predictions (PPD-19 config D, fallback B), "
    "top-k similar proteins (PPD-12 Milvus Lite) and Leiden cluster (PPD-17).\n"
    "- `POST /predict/structure`: upload a `.pdb` / `.cif` structure and run "
    "the PPD-10 DeepFRI models.\n"
    "- `GET /protein/{uniprot_id}/neighbors`: 1-hop or 2-hop PPI neighbors (PPD-14).\n"
    "- `GET /protein/{uniprot_id}/cluster`: Leiden cluster and statistics.\n"
    "- `POST /predict/toxicity`: ESM-2 + MLP protein toxicity probability (PPD-22).\n"
    "- `POST /predict/dti`: drug-target interaction pKd (PPD-22, Davis).\n"
    "- `POST /drugs/screen`: AutoDock Vina docking and ranking (PPD-22).\n"
    "- `GET /health`: Milvus Lite and JanusGraph connectivity."
)


def _error_response(status_code: int, code: str, message: str) -> JSONResponse:
    return JSONResponse(
        status_code=status_code,
        content={"error": {"code": code, "message": message}},
    )


def create_app() -> FastAPI:
    @asynccontextmanager
    async def lifespan(application: FastAPI):
        provider = application.dependency_overrides.get(get_settings, get_settings)
        try:
            settings = provider()
        except Exception as exc:  # noqa: BLE001
            logger.warning("settings unavailable during warm-up: %s", exc)
        else:
            warm_services(settings)
        yield

    app = FastAPI(
        title="Protein3D-PPI-DeepFRI API",
        version="0.1.0",
        description=DESCRIPTION,
        lifespan=lifespan,
    )

    @app.middleware("http")
    async def add_request_context(request: Request, call_next):
        request_id = request.headers.get("X-Request-ID") or uuid.uuid4().hex
        started = time.perf_counter()
        response = await call_next(request)
        duration_ms = round((time.perf_counter() - started) * 1000.0, 2)
        response.headers["X-Request-ID"] = request_id
        response.headers["X-Process-Time-Ms"] = f"{duration_ms}"
        logger.info(
            "request_id=%s method=%s path=%s status=%s duration_ms=%s",
            request_id,
            request.method,
            request.url.path,
            response.status_code,
            duration_ms,
        )
        return response

    @app.exception_handler(ApiError)
    async def handle_api_error(_request: Request, exc: ApiError) -> JSONResponse:
        return _error_response(exc.status_code, exc.code, exc.message)

    @app.exception_handler(RequestValidationError)
    async def handle_validation_error(
        _request: Request, exc: RequestValidationError
    ) -> JSONResponse:
        messages = []
        for error in exc.errors():
            location = ".".join(
                str(part)
                for part in error.get("loc", [])
                if part not in ("body", "query", "path")
            )
            message = str(error.get("msg", "invalid value"))
            messages.append(f"{location}: {message}" if location else message)
        return _error_response(
            422, "INVALID_REQUEST", "; ".join(messages) or "Invalid request"
        )

    @app.exception_handler(StarletteHTTPException)
    async def handle_http_error(
        _request: Request, exc: StarletteHTTPException
    ) -> JSONResponse:
        codes = {404: "NOT_FOUND", 405: "METHOD_NOT_ALLOWED", 422: "INVALID_REQUEST"}
        if exc.status_code >= 500:
            code = "INTERNAL_ERROR"
        else:
            code = codes.get(exc.status_code, "REQUEST_ERROR")
        return _error_response(exc.status_code, code, str(exc.detail))

    @app.exception_handler(Exception)
    async def handle_unexpected_error(_request: Request, exc: Exception) -> JSONResponse:
        logger.exception("unhandled error: %s", exc)
        return _error_response(500, "INTERNAL_ERROR", "Unexpected server error")

    app.include_router(health.router)
    app.include_router(predict.router)
    app.include_router(therapeutics.router)
    app.include_router(protein.router)
    return app


app = create_app()

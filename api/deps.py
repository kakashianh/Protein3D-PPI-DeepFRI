"""FastAPI dependency wiring for the API services."""

from __future__ import annotations

import logging
from functools import lru_cache

from fastapi import Depends

from .config import Settings, get_settings
from .services.clusters import ClusterService
from .services.graph import GraphService
from .services.inference import InferenceService
from .services.predictions import PredictionService
from .services.therapeutics import TherapeuticsService
from .services.vector_store import VectorStoreService


@lru_cache(maxsize=8)
def _vector_store(settings: Settings) -> VectorStoreService:
    return VectorStoreService(settings)


@lru_cache(maxsize=8)
def _predictions(settings: Settings) -> PredictionService:
    return PredictionService(settings)


@lru_cache(maxsize=8)
def _clusters(settings: Settings) -> ClusterService:
    return ClusterService(settings)


@lru_cache(maxsize=8)
def _graph(settings: Settings) -> GraphService:
    return GraphService(settings)


@lru_cache(maxsize=8)
def _inference(settings: Settings) -> InferenceService:
    return InferenceService(settings)


@lru_cache(maxsize=8)
def _therapeutics(settings: Settings) -> TherapeuticsService:
    return TherapeuticsService(settings)


def get_vector_service(
    settings: Settings = Depends(get_settings),
) -> VectorStoreService:
    return _vector_store(settings)


def get_prediction_service(
    settings: Settings = Depends(get_settings),
) -> PredictionService:
    return _predictions(settings)


def get_cluster_service(settings: Settings = Depends(get_settings)) -> ClusterService:
    return _clusters(settings)


def get_graph_service(settings: Settings = Depends(get_settings)) -> GraphService:
    return _graph(settings)


def get_inference_service(
    settings: Settings = Depends(get_settings),
) -> InferenceService:
    return _inference(settings)


def get_therapeutics_service(
    settings: Settings = Depends(get_settings),
) -> TherapeuticsService:
    return _therapeutics(settings)


logger = logging.getLogger("api")


def warm_services(settings: Settings) -> None:
    """Warm local caches so the first request is fast; never fail startup."""

    steps = (
        ("milvus", _vector_store, lambda service: service.health()),
        ("predictions", _predictions, lambda service: service.warm()),
        ("clusters", _clusters, lambda service: service.warm()),
        ("inference", _inference, lambda service: None),
    )
    for name, factory, action in steps:
        try:
            action(factory(settings))
        except Exception as exc:  # noqa: BLE001 - health reports missing deps
            logger.warning("warm-up skipped for %s: %s", name, exc)

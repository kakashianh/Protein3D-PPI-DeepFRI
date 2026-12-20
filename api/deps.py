"""FastAPI dependency wiring for the API services."""

from __future__ import annotations

from functools import lru_cache

from fastapi import Depends

from .config import Settings, get_settings
from .services.clusters import ClusterService
from .services.graph import GraphService
from .services.inference import InferenceService
from .services.predictions import PredictionService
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

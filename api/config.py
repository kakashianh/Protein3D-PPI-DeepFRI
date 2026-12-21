"""Runtime settings for the PPD-20 API (environment variables + defaults)."""

from __future__ import annotations

import os
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
NAMESPACES = ("MF", "BP", "CC")
DEFAULT_MODEL_VERSION = "deepfri-gcn-cpu-0.1"


def _env_path(name: str, default: Path) -> Path:
    value = os.environ.get(name)
    if not value:
        return default
    path = Path(value)
    return path if path.is_absolute() else REPO_ROOT / path


def _env_int(name: str, default: int) -> int:
    value = os.environ.get(name)
    if not value:
        return default
    try:
        number = int(value)
    except ValueError as exc:
        raise ValueError(f"{name} must be an integer, got {value!r}") from exc
    if number < 1:
        raise ValueError(f"{name} must be positive, got {number}")
    return number


def _env_float(name: str, default: float) -> float:
    value = os.environ.get(name)
    if not value:
        return default
    try:
        number = float(value)
    except ValueError as exc:
        raise ValueError(f"{name} must be a number, got {value!r}") from exc
    if number <= 0:
        raise ValueError(f"{name} must be positive, got {number}")
    return number


@dataclass(frozen=True)
class Settings:
    data_root: Path
    milvus_db: Path
    janusgraph_url: str
    predictions_dir: Path
    primary_config: str
    fallback_config: str
    go_obo_path: Path
    deepfri_go_predictions: Path
    clusters_dir: Path
    deepfri_models_dir: Path
    max_upload_bytes: int
    max_top_k: int
    max_neighbors: int
    max_length: int
    cmap_threshold: float
    namespaces: tuple[str, ...] = NAMESPACES
    therapeutics_models_dir: Path = REPO_ROOT / "models" / "therapeutics"
    therapeutics_config: Path = REPO_ROOT / "therapeutics" / "config.yaml"
    max_sequence_length: int = 2000


def load_settings() -> Settings:
    """Build settings from environment variables; paths default to the repo."""

    data_root = _env_path("API_DATA_ROOT", REPO_ROOT / "ingestion" / "data")
    return Settings(
        data_root=data_root,
        milvus_db=_env_path(
            "MILVUS_DB_PATH", data_root / "processed" / "vector_db" / "milvus_lite.db"
        ),
        janusgraph_url=os.environ.get("JANUSGRAPH_URL", "ws://127.0.0.1:8182/gremlin"),
        predictions_dir=_env_path(
            "PREDICTIONS_DIR", data_root / "processed" / "ablation_predictions"
        ),
        primary_config=os.environ.get("PRIMARY_CONFIG", "D").upper(),
        fallback_config=os.environ.get("FALLBACK_CONFIG", "B").upper(),
        go_obo_path=_env_path("GO_OBO_PATH", data_root / "raw" / "sources" / "go-basic.obo"),
        deepfri_go_predictions=_env_path(
            "DEEPFRI_GO_PREDICTIONS", data_root / "processed" / "deepfri_batch" / "go_predictions"
        ),
        clusters_dir=_env_path("CLUSTERS_DIR", data_root / "processed" / "clusters"),
        deepfri_models_dir=_env_path(
            "DEEPFRI_MODELS_DIR", REPO_ROOT / "models" / "deepfri" / "trained_models"
        ),
        max_upload_bytes=_env_int("API_MAX_UPLOAD_BYTES", 5 * 1024 * 1024),
        max_top_k=_env_int("API_MAX_TOP_K", 100),
        max_neighbors=_env_int("API_MAX_NEIGHBORS", 100),
        max_length=_env_int("DEEPFRI_MAX_LENGTH", 1500),
        cmap_threshold=_env_float("CONTACT_MAP_THRESHOLD", 10.0),
        therapeutics_models_dir=_env_path(
            "THERAPEUTICS_MODELS_DIR", REPO_ROOT / "models" / "therapeutics"
        ),
        therapeutics_config=_env_path(
            "THERAPEUTICS_CONFIG", REPO_ROOT / "therapeutics" / "config.yaml"
        ),
        max_sequence_length=_env_int("API_MAX_SEQUENCE_LENGTH", 2000),
    )


@lru_cache(maxsize=1)
def get_settings() -> Settings:
    return load_settings()

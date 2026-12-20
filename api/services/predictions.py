"""GO predictions for the serving API (PPD-19 config D, fallback B)."""

from __future__ import annotations

import threading
from pathlib import Path

import pandas as pd

from ..config import Settings
from ..errors import ApiError
from .go_names import GoNameLookup

REQUIRED_COLUMNS = ("uniprot_id", "go_id", "score", "namespace", "model_version")


class PredictionService:
    """Read PPD-19 per-seed predictions and rank the top GO terms per namespace."""

    def __init__(self, settings: Settings, names: GoNameLookup | None = None):
        self.settings = settings
        self._names = names or GoNameLookup(
            settings.go_obo_path, settings.deepfri_go_predictions
        )
        self._cache: dict[tuple[str, str], dict[str, list[dict]]] = {}
        self._lock = threading.Lock()

    def _predictions_path(self, config_id: str, namespace: str) -> Path:
        return (
            Path(self.settings.predictions_dir)
            / config_id
            / namespace
            / "predictions_seed0.parquet"
        )

    def _grouped(self, config_id: str, namespace: str) -> dict[str, list[dict]]:
        key = (config_id, namespace)
        with self._lock:
            cached = self._cache.get(key)
            if cached is not None:
                return cached
        path = self._predictions_path(config_id, namespace)
        if not path.is_file():
            raise ApiError(
                503,
                "DEPENDENCY_UNAVAILABLE",
                f"Prediction file not found: {path}",
            )
        try:
            frame = pd.read_parquet(path, columns=list(REQUIRED_COLUMNS))
        except Exception as exc:  # noqa: BLE001
            raise ApiError(
                503, "DEPENDENCY_UNAVAILABLE", f"Cannot read prediction file {path}: {exc}"
            ) from exc
        grouped: dict[str, list[dict]] = {}
        for row in frame.itertuples(index=False):
            go_id = str(row.go_id)
            grouped.setdefault(str(row.uniprot_id), []).append(
                {
                    "go_id": go_id,
                    "name": self._names.lookup(go_id),
                    "namespace": str(row.namespace),
                    "score": float(row.score),
                    "model_version": str(row.model_version),
                }
            )
        with self._lock:
            self._cache[key] = grouped
        return grouped

    def warm(self) -> None:
        """Load all configured prediction files (used during app startup)."""

        configs = [
            c
            for c in (self.settings.primary_config, self.settings.fallback_config)
            if c
        ]
        for config_id in dict.fromkeys(configs):
            for namespace in self.settings.namespaces:
                self._grouped(config_id, namespace)

    def _select_config(
        self, uniprot_id: str
    ) -> dict[str, dict[str, list[dict]]]:
        """Return grouped predictions of the first config that has the protein."""

        configs = [
            c
            for c in (self.settings.primary_config, self.settings.fallback_config)
            if c
        ]
        for config_id in dict.fromkeys(configs):
            grouped = {
                namespace: self._grouped(config_id, namespace)
                for namespace in self.settings.namespaces
            }
            if any(uniprot_id in grouped[namespace] for namespace in grouped):
                return grouped
        return {}

    def for_protein(self, uniprot_id: str, top_k: int) -> tuple[list[dict], str | None]:
        """Return up to ``top_k`` GO terms per namespace and their model version."""

        results: list[dict] = []
        model_version: str | None = None
        grouped = self._select_config(uniprot_id)
        for namespace in self.settings.namespaces:
            entries = grouped.get(namespace, {}).get(uniprot_id)
            if not entries:
                continue
            ranked = sorted(entries, key=lambda item: (-item["score"], item["go_id"]))
            if model_version is None:
                model_version = ranked[0]["model_version"]
            for item in ranked[:top_k]:
                results.append(
                    {
                        "go_id": item["go_id"],
                        "name": item["name"],
                        "namespace": item["namespace"],
                        "score": round(item["score"], 6),
                    }
                )
        return results, model_version

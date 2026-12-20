"""Leiden cluster lookup from the PPD-17 Parquet tables."""

from __future__ import annotations

import threading
from pathlib import Path

import pandas as pd

from ..config import Settings
from ..errors import ApiError

CLUSTER_COLUMNS = ("cluster_id", "uniprot_id", "degree", "has_disease_gene")
STATS_COLUMNS = (
    "cluster_id",
    "size",
    "density",
    "n_disease_genes",
    "disease_ratio",
    "top_go_terms",
    "is_abnormal",
    "reason",
)


class ClusterService:
    def __init__(self, settings: Settings):
        self.settings = settings
        self._clusters: dict[str, dict] | None = None
        self._stats: dict[int, dict] | None = None
        self._lock = threading.Lock()

    def _load(self) -> None:
        if self._clusters is not None and self._stats is not None:
            return
        clusters_path = Path(self.settings.clusters_dir) / "clusters.parquet"
        stats_path = Path(self.settings.clusters_dir) / "cluster_stats.parquet"
        for path in (clusters_path, stats_path):
            if not path.is_file():
                raise ApiError(
                    503, "DEPENDENCY_UNAVAILABLE", f"Cluster table not found: {path}"
                )
        try:
            clusters = pd.read_parquet(clusters_path, columns=list(CLUSTER_COLUMNS))
            stats = pd.read_parquet(stats_path, columns=list(STATS_COLUMNS))
        except Exception as exc:  # noqa: BLE001
            raise ApiError(
                503, "DEPENDENCY_UNAVAILABLE", f"Cannot read cluster tables: {exc}"
            ) from exc
        self._clusters = {
            str(row.uniprot_id): {
                "cluster_id": int(row.cluster_id),
                "degree": int(row.degree),
                "has_disease_gene": bool(row.has_disease_gene),
            }
            for row in clusters.itertuples(index=False)
        }
        self._stats = {
            int(row.cluster_id): {
                "size": int(row.size),
                "density": float(row.density),
                "n_disease_genes": int(row.n_disease_genes),
                "disease_ratio": float(row.disease_ratio),
                "top_go_terms": str(row.top_go_terms or ""),
                "is_abnormal": bool(row.is_abnormal),
                "reason": str(row.reason or ""),
            }
            for row in stats.itertuples(index=False)
        }

    def warm(self) -> None:
        """Load the cluster tables (used during app startup)."""

        with self._lock:
            self._load()

    def get(self, uniprot_id: str) -> dict | None:
        with self._lock:
            self._load()
            row = self._clusters.get(uniprot_id)
            if row is None:
                return None
            stats = self._stats.get(row["cluster_id"])
        if stats is None:
            return None
        return {
            "cluster_id": row["cluster_id"],
            **stats,
            "has_disease_gene": row["has_disease_gene"],
            "degree": row["degree"],
        }

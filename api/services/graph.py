"""JanusGraph neighbor queries through the PPD-14 helpers."""

from __future__ import annotations

from ..config import Settings
from ..errors import ApiError


class GraphService:
    def __init__(self, settings: Settings):
        self.settings = settings

    def health(self) -> dict:
        try:
            from graph.queries import count_proteins

            count = count_proteins(url=self.settings.janusgraph_url)
            return {"status": "ok", "proteins": int(count)}
        except Exception as exc:  # noqa: BLE001 - health reports instead of raising
            return {"status": "unavailable", "message": str(exc)}

    def neighbors(self, uniprot_id: str, hops: int, limit: int) -> list[dict]:
        try:
            from graph.queries import neighbors_1, neighbors_2

            query = neighbors_1 if hops == 1 else neighbors_2
            rows = query(uniprot_id, limit=limit, url=self.settings.janusgraph_url)
        except Exception as exc:  # noqa: BLE001
            raise ApiError(
                503, "DEPENDENCY_UNAVAILABLE", f"JanusGraph is unavailable: {exc}"
            ) from exc
        return [
            {
                "uniprot_id": str(row["uniprot_id"]),
                "gene_name": str(row.get("gene_name") or ""),
                "score": int(row["score"]),
            }
            for row in rows
        ]

"""Data quality statistics for the PPD-6 tables."""

from __future__ import annotations

import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import pyarrow.parquet as pq


def _table(directory: Path, columns: list[str] | None = None):
    directory = Path(directory)
    if not directory.is_dir() or not any(directory.glob("part-*.parquet")):
        return None
    return pq.read_table(directory, columns=columns)


def compute_stats(interim_dir: Path) -> dict:
    interim_dir = Path(interim_dir)
    proteins = _table(interim_dir / "proteins")
    annotations = _table(interim_dir / "go_annotations")
    edges = _table(interim_dir / "ppi_edges")

    stats: dict = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "counts": {
            "proteins": proteins.num_rows if proteins is not None else 0,
            "go_annotations": annotations.num_rows if annotations is not None else 0,
            "ppi_edges": edges.num_rows if edges is not None else 0,
        },
    }

    if proteins is not None:
        lengths = proteins.column("length").to_pylist()
        stats["proteins"] = {
            "length_min": min(lengths) if lengths else 0,
            "length_max": max(lengths) if lengths else 0,
            "source_versions": sorted(set(proteins.column("source_version").to_pylist())),
        }

    if annotations is not None:
        evidence = Counter(annotations.column("evidence_code").to_pylist())
        namespaces = Counter(annotations.column("namespace").to_pylist())
        total = annotations.num_rows or 1
        stats["go"] = {
            "namespaces": dict(namespaces),
            "top_evidence_codes": dict(evidence.most_common(10)),
            "iea_count": evidence.get("IEA", 0),
            "iea_ratio": round(evidence.get("IEA", 0) / total, 4),
            "ipi_count": evidence.get("IPI", 0),
            "ipi_ratio": round(evidence.get("IPI", 0) / total, 4),
            "negative_count": sum(annotations.column("is_negative").to_pylist()),
            "source_versions": sorted(set(annotations.column("source_version").to_pylist())),
        }

    if edges is not None:
        scores = edges.column("combined_score").to_pylist()
        edge_proteins = set(edges.column("protein_a").to_pylist()) | set(
            edges.column("protein_b").to_pylist()
        )
        protein_ids = (
            set(proteins.column("uniprot_id").to_pylist()) if proteins is not None else set()
        )
        stats["ppi"] = {
            "score_min": min(scores) if scores else 0,
            "score_max": max(scores) if scores else 0,
            "unique_proteins": len(edge_proteins),
            "proteins_in_protein_table": len(edge_proteins & protein_ids) if protein_ids else 0,
            "source_versions": sorted(set(edges.column("source_version").to_pylist())),
        }

    return stats


def write_stats(interim_dir: Path) -> dict:
    stats = compute_stats(interim_dir)
    path = Path(interim_dir) / "data_stats.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(stats, indent=2), encoding="utf-8")
    return stats

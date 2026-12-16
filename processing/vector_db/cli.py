"""Command line entry point for the PPD-12 vector store."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import yaml

from .schema import (
    COLLECTION_NAME,
    DEFAULT_DIM,
    DEFAULT_EF_CONSTRUCTION,
    DEFAULT_HNSW_M,
    DEFAULT_INDEX_TYPE,
    DEFAULT_MAX_K,
    DEFAULT_METRIC,
    DEFAULT_SEARCH_EF,
    NAMESPACES,
    CollectionSettings,
)
from .store import ProteinVectorStore, load_records

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = REPO_ROOT / "processing" / "vector_db" / "config.yaml"
DATA_DIR = REPO_ROOT / "ingestion" / "data"
DEFAULT_DB = DATA_DIR / "processed" / "vector_db" / "milvus_lite.db"
DEFAULT_EMBEDDINGS = DATA_DIR / "processed" / "deepfri_batch" / "embeddings"
DEFAULT_GO_PREDICTIONS = DATA_DIR / "processed" / "deepfri_batch" / "go_predictions"
DEFAULT_PROTEINS = DATA_DIR / "interim" / "proteins"


def _config_defaults(path: Path) -> dict:
    if not path.is_file():
        return {}
    with Path(path).open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle) or {}


def _path(value, fallback: Path | None = None) -> Path:
    if value is None:
        return fallback
    path = Path(value)
    return path if path.is_absolute() else REPO_ROOT / path


def build_parser(defaults: dict | None = None) -> argparse.ArgumentParser:
    defaults = defaults or {}
    parser = argparse.ArgumentParser(
        prog="vector_db",
        description="Store DeepFRI protein embeddings in Milvus Lite and query top-k neighbours.",
    )
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--db", type=Path, default=_path(defaults.get("db_path"), DEFAULT_DB))
    parser.add_argument("--collection", default=defaults.get("collection", COLLECTION_NAME))
    parser.add_argument("--dim", type=int, default=defaults.get("dim", DEFAULT_DIM))
    parser.add_argument("--metric", default=defaults.get("metric", DEFAULT_METRIC))
    parser.add_argument("--index-type", default=defaults.get("index_type", DEFAULT_INDEX_TYPE))
    parser.add_argument("--max-k", type=int, default=defaults.get("max_k", DEFAULT_MAX_K))

    commands = parser.add_subparsers(dest="command", required=True)

    upsert = commands.add_parser("upsert", help="Load the PPD-11 tables and upsert them.")
    upsert.add_argument(
        "--embeddings",
        type=Path,
        default=_path(defaults.get("embeddings"), DEFAULT_EMBEDDINGS),
    )
    upsert.add_argument(
        "--go-predictions",
        type=Path,
        default=_path(defaults.get("go_predictions"), DEFAULT_GO_PREDICTIONS),
    )
    upsert.add_argument(
        "--proteins",
        type=Path,
        default=_path(defaults.get("proteins"), DEFAULT_PROTEINS),
    )
    upsert.add_argument("--go-top-k", type=int, default=defaults.get("go_top_k", 10))

    search = commands.add_parser("search", help="Top-k neighbours by UniProt ID or by vector.")
    source = search.add_mutually_exclusive_group(required=True)
    source.add_argument("--uniprot", help="Use the stored embedding of this protein.")
    source.add_argument("--vector", type=Path, help="Path to a .npy file with one vector.")
    search.add_argument("--k", type=int, default=10)
    search.add_argument("--namespace", type=str.upper, default=None, choices=list(NAMESPACES))

    get = commands.add_parser("get", help="Show the stored metadata of one protein.")
    get.add_argument("--uniprot", required=True)

    commands.add_parser("info", help="Show the collection settings and size.")
    return parser


def _collection_settings(args, defaults: dict) -> CollectionSettings:
    return CollectionSettings(
        name=args.collection,
        dim=args.dim,
        metric=args.metric,
        index_type=args.index_type,
        hnsw_m=defaults.get("hnsw_m", DEFAULT_HNSW_M),
        ef_construction=defaults.get("ef_construction", DEFAULT_EF_CONSTRUCTION),
        search_ef=defaults.get("search_ef", DEFAULT_SEARCH_EF),
        max_k=args.max_k,
    )


def _print(payload) -> None:
    print(json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False))


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    defaults = _config_defaults(args.config) if args.config else {}
    args = build_parser(defaults).parse_args(argv)
    settings = _collection_settings(args, defaults)
    store = ProteinVectorStore(args.db, settings)

    if args.command == "upsert":
        records = load_records(
            args.embeddings,
            go_predictions_path=args.go_predictions,
            proteins_path=args.proteins,
            go_top_k=args.go_top_k,
            dim=settings.dim,
        )
        summary = store.upsert(records)
        summary["collection_size"] = store.count()
        _print(summary)
        return 0
    if args.command == "info":
        _print(
            {
                "db_path": str(args.db),
                "collection": settings.name,
                "dim": settings.dim,
                "metric": settings.metric,
                "index_type": settings.index_type,
                "records": store.count(),
            }
        )
        return 0
    if args.command == "get":
        rows = store.get_by_id(args.uniprot)
        if not rows:
            print(f"{args.uniprot} is not in the collection")
            return 1
        _print(rows)
        return 0
    try:
        if args.vector is not None:
            hits = store.search_by_vector(np.load(args.vector), args.k, namespace=args.namespace)
        else:
            hits = store.search_by_uniprot(args.uniprot, args.k, namespace=args.namespace)
    except (KeyError, ValueError) as exc:
        print(exc.args[0] if exc.args else exc)
        return 1
    _print(hits)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

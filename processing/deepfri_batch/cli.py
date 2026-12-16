"""Command line entry point for the PPD-11 batch DeepFRI job."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import yaml

from deepfri_infer.core import DEFAULT_CMAP_THRESHOLD, DEFAULT_MAX_LENGTH, DEFAULT_TOP_K

from .core import (
    DEFAULT_BATCH_SIZE,
    DEFAULT_DATASET_VERSION,
    DEFAULT_NAMESPACES,
    DEFAULT_PARTITIONS,
)
from .job import DEFAULT_IDS_FILE, DEFAULT_MODELS_DIR, JobSettings, run

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = REPO_ROOT / "processing" / "deepfri_batch" / "config.yaml"


def _config_defaults(path: Path) -> dict:
    if not path.is_file():
        return {}
    with Path(path).open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle) or {}


def _path(value) -> Path | None:
    if value is None:
        return None
    path = Path(value)
    return path if path.is_absolute() else REPO_ROOT / path


def build_parser(defaults: dict | None = None) -> argparse.ArgumentParser:
    defaults = defaults or {}
    parser = argparse.ArgumentParser(
        prog="deepfri_batch",
        description="Run DeepFRI on the residue and contact map tables with PySpark.",
    )
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--data-root", type=Path, default=_path(defaults.get("data_root")))
    parser.add_argument("--output", type=Path, default=_path(defaults.get("output")))
    parser.add_argument("--residues-dir", type=Path, default=None)
    parser.add_argument("--contact-maps-dir", type=Path, default=None)
    parser.add_argument("--splits", type=Path, default=None)
    parser.add_argument(
        "--models-dir", type=Path, default=_path(defaults.get("models_dir", DEFAULT_MODELS_DIR))
    )
    parser.add_argument(
        "--ids-file", type=Path, default=_path(defaults.get("ids_file", DEFAULT_IDS_FILE))
    )
    parser.add_argument(
        "--dataset-version", default=defaults.get("dataset_version", DEFAULT_DATASET_VERSION)
    )
    parser.add_argument(
        "--namespaces",
        default=",".join(defaults.get("namespaces") or DEFAULT_NAMESPACES),
        help="Comma separated ontology list, for example MF,BP,CC.",
    )
    parser.add_argument("--top-k", type=int, default=defaults.get("top_k", DEFAULT_TOP_K))
    parser.add_argument(
        "--max-length", type=int, default=defaults.get("max_length", DEFAULT_MAX_LENGTH)
    )
    parser.add_argument(
        "--cmap-threshold",
        type=float,
        default=defaults.get("cmap_threshold", DEFAULT_CMAP_THRESHOLD),
    )
    parser.add_argument("--inference-version", default=None)
    parser.add_argument(
        "--batch-size", type=int, default=defaults.get("batch_size", DEFAULT_BATCH_SIZE)
    )
    parser.add_argument(
        "--partitions", type=int, default=defaults.get("partitions", DEFAULT_PARTITIONS)
    )
    parser.add_argument("--master", default=defaults.get("master", "local[*]"))
    parser.add_argument("--driver-memory", default=defaults.get("driver_memory", "2g"))
    parser.add_argument(
        "--shuffle-partitions", type=int, default=defaults.get("shuffle_partitions", 8)
    )
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument(
        "--force",
        action="store_true",
        help="Ignore the cached embeddings and predict every protein again.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="List what would run, without starting Spark or TensorFlow.",
    )
    parser.add_argument("--json", action="store_true", help="Print the summary as JSON.")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    defaults = _config_defaults(args.config) if args.config else {}
    # Re-parse with the config file, so the YAML values become the defaults.
    args = build_parser(defaults).parse_args(argv)

    namespaces = tuple(
        chunk.strip().upper() for chunk in (args.namespaces or "").split(",") if chunk.strip()
    )
    settings = JobSettings(
        data_root=args.data_root or REPO_ROOT / "ingestion" / "data",
        output=args.output,
        residues_dir=args.residues_dir,
        contact_maps_dir=args.contact_maps_dir,
        splits_path=args.splits,
        models_dir=args.models_dir or DEFAULT_MODELS_DIR,
        id_file=args.ids_file,
        dataset_version=args.dataset_version,
        namespaces=namespaces or DEFAULT_NAMESPACES,
        top_k=args.top_k,
        max_length=args.max_length,
        cmap_threshold=args.cmap_threshold,
        inference_version=args.inference_version,
        batch_size=args.batch_size,
        partitions=args.partitions,
        master=args.master,
        driver_memory=args.driver_memory,
        shuffle_partitions=args.shuffle_partitions,
        limit=args.limit,
        force=args.force,
        dry_run=args.dry_run,
    )
    summary = run(settings)
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(
            "DeepFRI batch: {ok} ok, {failed} failed, {cached} cached of {requested} proteins"
            .format(
                ok=summary.get("proteins_ok", 0),
                failed=summary.get("proteins_failed", 0),
                cached=summary.get("proteins_cached", 0),
                requested=summary.get("proteins_requested", 0),
            )
        )
        for name, seconds in summary.get("timings_seconds", {}).items():
            print(f"  {name}: {seconds}")
    return 1 if summary.get("proteins_failed") and not summary.get("dry_run") else 0


if __name__ == "__main__":
    raise SystemExit(main())

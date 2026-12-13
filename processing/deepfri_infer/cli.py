"""Command line entry point for the PPD-10 DeepFRI inference job."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .core import DEFAULT_CMAP_THRESHOLD, DEFAULT_MAX_LENGTH, DEFAULT_NAMESPACES, DEFAULT_TOP_K
from .job import (
    DEFAULT_DATASET_VERSION,
    DEFAULT_INFERENCE_VERSION,
    JobSettings,
    run,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DATA_ROOT = REPO_ROOT / "ingestion" / "data"
DEFAULT_MODELS_DIR = REPO_ROOT / "models" / "deepfri" / "trained_models"
DEFAULT_IDS_FILE = REPO_ROOT / ".task" / "PPD-5" / "demo_ids_100.csv"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="deepfri_infer",
        description="Run pretrained DeepFRI on PPD-7 residues and PPD-8 contact maps.",
    )
    parser.add_argument("--data-root", type=Path, default=DEFAULT_DATA_ROOT)
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument("--residues-dir", type=Path, default=None)
    parser.add_argument("--contact-maps-dir", type=Path, default=None)
    parser.add_argument("--splits", type=Path, default=None)
    parser.add_argument("--models-dir", type=Path, default=DEFAULT_MODELS_DIR)
    parser.add_argument("--ids-file", type=Path, default=DEFAULT_IDS_FILE)
    parser.add_argument("--dataset-version", default=DEFAULT_DATASET_VERSION)
    parser.add_argument("--inference-version", default=DEFAULT_INFERENCE_VERSION)
    parser.add_argument(
        "--namespaces",
        default=",".join(DEFAULT_NAMESPACES),
        help="Comma separated ontology list, for example MF,BP,CC.",
    )
    parser.add_argument("--top-k", type=int, default=DEFAULT_TOP_K)
    parser.add_argument("--max-length", type=int, default=DEFAULT_MAX_LENGTH)
    parser.add_argument("--cmap-threshold", type=float, default=DEFAULT_CMAP_THRESHOLD)
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Check inputs without loading a model. No TensorFlow needed.",
    )
    parser.add_argument(
        "--sample-output",
        type=Path,
        default=None,
        help="Write a small JSON sample, for example docs/samples/deepfri_output.json.",
    )
    parser.add_argument("--sample-size", type=int, default=5)
    parser.add_argument("--json", action="store_true", help="Print the summary as JSON.")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    namespaces = tuple(
        chunk.strip().upper() for chunk in args.namespaces.split(",") if chunk.strip()
    )
    settings = JobSettings(
        data_root=args.data_root,
        output=args.output,
        residues_dir=args.residues_dir,
        contact_maps_dir=args.contact_maps_dir,
        splits_path=args.splits,
        models_dir=args.models_dir,
        id_file=args.ids_file,
        dataset_version=args.dataset_version,
        namespaces=namespaces,
        top_k=args.top_k,
        max_length=args.max_length,
        cmap_threshold=args.cmap_threshold,
        inference_version=args.inference_version,
        limit=args.limit,
        dry_run=args.dry_run,
        sample_output=args.sample_output,
        sample_size=args.sample_size,
    )
    summary = run(settings)
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(
            "DeepFRI: {ready}/{requested} proteins ready, {failed} failed, "
            "{embeddings} embeddings, {predictions} GO rows".format(
                ready=summary.get("proteins_ready", 0),
                requested=summary.get("proteins_requested", 0),
                failed=summary.get("proteins_failed", 0),
                embeddings=summary.get("embeddings", 0),
                predictions=summary.get("go_predictions", 0),
            )
        )
        for name, seconds in summary.get("timings_seconds", {}).items():
            print(f"  {name}: {seconds}")
    return 1 if summary.get("proteins_failed") and not summary.get("dry_run") else 0

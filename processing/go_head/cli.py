"""Command line entry point for the PPD-13 GO head."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import yaml

from .predict import run_predict
from .train import EPOCHS, MODEL_VERSION, PATIENCE, run_training

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = REPO_ROOT / "processing" / "go_head" / "config.yaml"
DATA_DIR = REPO_ROOT / "ingestion" / "data"
DEFAULT_EMBEDDINGS = DATA_DIR / "processed" / "deepfri_batch" / "embeddings"
DEFAULT_SPLITS = DATA_DIR / "processed" / "splits" / "splits.parquet"
DEFAULT_LABELS = DATA_DIR / "processed" / "splits" / "go_annotations_filtered.parquet"
DEFAULT_MODELS_DIR = REPO_ROOT / "models" / "go_head"
DEFAULT_LOGS_DIR = DATA_DIR / "processed" / "go_head"
DEFAULT_PREDICTIONS_DIR = DATA_DIR / "processed" / "go_head_predictions"


def _config_defaults(path: Path) -> dict:
    if not path.is_file():
        return {}
    with Path(path).open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle) or {}


def _path(value, fallback: Path) -> Path:
    if value is None:
        return fallback
    path = Path(value)
    return path if path.is_absolute() else REPO_ROOT / path


def _namespaces(value) -> tuple[str, ...]:
    if isinstance(value, str):
        value = value.split(",")
    return tuple(str(item).strip().upper() for item in value if str(item).strip())


def build_parser(defaults: dict | None = None) -> argparse.ArgumentParser:
    defaults = defaults or {}
    parser = argparse.ArgumentParser(
        prog="go_head",
        description="Train the GO head on DeepFRI embeddings and write predictions.",
    )
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--embeddings", type=Path, default=_path(defaults.get("embeddings"), DEFAULT_EMBEDDINGS))
    parser.add_argument("--splits", type=Path, default=_path(defaults.get("splits"), DEFAULT_SPLITS))
    parser.add_argument("--labels", type=Path, default=_path(defaults.get("labels"), DEFAULT_LABELS))
    parser.add_argument(
        "--models-dir", type=Path, default=_path(defaults.get("models_dir"), DEFAULT_MODELS_DIR)
    )
    parser.add_argument("--logs-dir", type=Path, default=_path(defaults.get("logs_dir"), DEFAULT_LOGS_DIR))
    parser.add_argument(
        "--predictions-dir",
        type=Path,
        default=_path(defaults.get("predictions_dir"), DEFAULT_PREDICTIONS_DIR),
    )
    parser.add_argument(
        "--namespaces", default=",".join(defaults.get("namespaces") or ("MF", "BP", "CC"))
    )
    parser.add_argument("--min-positives", type=int, default=defaults.get("min_positives", 3))
    parser.add_argument(
        "--seeds",
        default=",".join(str(seed) for seed in defaults.get("seeds", [0, 1, 2])),
        help="Comma separated seeds for the best config.",
    )
    parser.add_argument("--epochs", type=int, default=defaults.get("epochs", EPOCHS))
    parser.add_argument("--patience", type=int, default=defaults.get("patience", PATIENCE))
    parser.add_argument("--model-version", default=defaults.get("model_version", MODEL_VERSION))
    parser.add_argument("--top-k", type=int, default=5)

    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("train", help="Grid on val, then train the best config with each seed.")
    commands.add_parser("predict", help="Score every protein and write go_head_predictions.")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    defaults = _config_defaults(args.config) if args.config else {}
    args = build_parser(defaults).parse_args(argv)

    namespaces = _namespaces(args.namespaces)
    if args.command == "train":
        summary = run_training(
            embeddings_path=args.embeddings,
            splits_path=args.splits,
            labels_path=args.labels,
            models_dir=args.models_dir,
            logs_dir=args.logs_dir,
            namespaces=namespaces,
            min_positives=args.min_positives,
            seeds=tuple(int(chunk) for chunk in str(args.seeds).split(",") if chunk.strip()),
            epochs=args.epochs,
            patience=args.patience,
            grid=defaults.get("grid"),
            model_version=args.model_version,
        )
    else:
        summary = run_predict(
            models_dir=args.models_dir,
            embeddings_path=args.embeddings,
            splits_path=args.splits,
            output_dir=args.predictions_dir,
            namespaces=namespaces,
            top_k=args.top_k,
        )
    print(json.dumps(summary, indent=2, sort_keys=True, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

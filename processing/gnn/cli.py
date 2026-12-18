"""Command line entry point for the PPD-16 GNN."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import yaml

from .compare import compare_models
from .predict import run_predict
from .train import TrainConfig, run_training

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = REPO_ROOT / "processing" / "gnn" / "config.yaml"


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


def _items(value) -> tuple[str, ...]:
    if isinstance(value, str):
        value = value.split(",")
    return tuple(str(item).strip() for item in value if str(item).strip())


def build_parser(defaults: dict) -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="gnn", description="Train GraphSAGE/GAT on the PPD-15 PPI graph."
    )
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument(
        "--graph-root", type=Path, default=_path(defaults.get("graph_root"), REPO_ROOT / "graph" / "exports")
    )
    parser.add_argument("--export-prefix", default=defaults.get("export_prefix", "v1.0-demo100"))
    parser.add_argument("--models-dir", type=Path, default=_path(defaults.get("models_dir"), REPO_ROOT / "models" / "gnn"))
    parser.add_argument(
        "--logs-dir",
        type=Path,
        default=_path(defaults.get("logs_dir"), REPO_ROOT / "ingestion" / "data" / "processed" / "gnn"),
    )
    parser.add_argument(
        "--predictions-dir",
        type=Path,
        default=_path(
            defaults.get("predictions_dir"),
            REPO_ROOT / "ingestion" / "data" / "processed" / "gnn_predictions",
        ),
    )
    parser.add_argument(
        "--baseline-predictions",
        type=Path,
        default=_path(
            defaults.get("baseline_predictions"),
            REPO_ROOT / "ingestion" / "data" / "processed" / "go_head_predictions",
        ),
    )
    parser.add_argument(
        "--labels",
        type=Path,
        default=_path(
            defaults.get("labels"),
            REPO_ROOT / "ingestion" / "data" / "processed" / "splits" / "go_annotations_filtered.parquet",
        ),
    )
    parser.add_argument("--comparison-csv", type=Path, default=_path(defaults.get("comparison_csv"), REPO_ROOT / "results" / "gnn_comparison.csv"))
    parser.add_argument("--comparison-md", type=Path, default=_path(defaults.get("comparison_md"), REPO_ROOT / "results" / "gnn_comparison.md"))
    parser.add_argument("--namespaces", default=",".join(defaults.get("namespaces") or ("MF", "BP", "CC")))
    parser.add_argument("--models", default=",".join(defaults.get("models") or ("graphsage", "gat")))
    parser.add_argument("--seeds", default=",".join(str(seed) for seed in defaults.get("seeds") or (0, 1, 2)))
    parser.add_argument("--min-positives", type=int, default=defaults.get("min_positives", 3))
    parser.add_argument("--epochs", type=int, default=defaults.get("epochs", 200))
    parser.add_argument("--patience", type=int, default=defaults.get("patience", 20))
    parser.add_argument("--hidden", type=int, default=defaults.get("hidden", 128))
    parser.add_argument("--dropout", type=float, default=defaults.get("dropout", 0.2))
    parser.add_argument("--lr", type=float, default=defaults.get("lr", 0.001))
    parser.add_argument("--weight-decay", type=float, default=defaults.get("weight_decay", 1e-5))
    parser.add_argument("--heads", type=int, default=defaults.get("heads", 4))
    parser.add_argument("--pos-weight-cap", type=float, default=defaults.get("pos_weight_cap", 20.0))

    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("train", help="Train models and seeds for each namespace.")
    commands.add_parser("predict", help="Write predictions in the PPD-18 format.")
    commands.add_parser("compare", help="Compare GNN with the PPD-13 baseline.")
    commands.add_parser("all", help="Run train, predict and compare.")
    return parser


def main(argv: list[str] | None = None) -> int:
    pre = argparse.ArgumentParser(add_help=False)
    pre.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    known, _ = pre.parse_known_args(argv)
    args = build_parser(_config_defaults(known.config)).parse_args(argv)

    namespaces = tuple(item.upper() for item in _items(args.namespaces))
    models = tuple(item.lower() for item in _items(args.models))
    seeds = tuple(int(item) for item in _items(args.seeds))
    config = TrainConfig(
        hidden=args.hidden,
        dropout=args.dropout,
        lr=args.lr,
        epochs=args.epochs,
        patience=args.patience,
        weight_decay=args.weight_decay,
        heads=args.heads,
        pos_weight_cap=args.pos_weight_cap,
    )

    output = {}
    if args.command in ("train", "all"):
        output["train"] = run_training(
            args.graph_root,
            args.export_prefix,
            args.models_dir,
            args.logs_dir,
            namespaces=namespaces,
            models=models,
            seeds=seeds,
            min_positives=args.min_positives,
            config=config,
        )
    if args.command in ("predict", "all"):
        output["predict"] = run_predict(
            args.graph_root,
            args.export_prefix,
            args.models_dir,
            args.predictions_dir,
            namespaces=namespaces,
            models=models,
        )
    if args.command in ("compare", "all"):
        output["compare"] = compare_models(
            args.graph_root,
            args.export_prefix,
            args.baseline_predictions,
            args.predictions_dir,
            args.labels,
            models=models,
            namespaces=namespaces,
            out_csv=args.comparison_csv,
            out_md=args.comparison_md,
        )
    print(json.dumps(output, indent=2, sort_keys=True, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

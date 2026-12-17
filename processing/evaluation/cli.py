"""Command line entry point for PPD-18 metrics."""

from __future__ import annotations

import argparse
import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from .evaluate import NAMESPACES, SPLITS, evaluate, load_labels, load_predictions
from .metrics import AUPR_MODES

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = REPO_ROOT / "ingestion" / "data"
DEFAULT_PRED = DATA_DIR / "processed" / "go_head_predictions"
DEFAULT_LABELS = DATA_DIR / "processed" / "splits" / "go_annotations_filtered.parquet"
DEFAULT_SPLITS = DATA_DIR / "processed" / "splits" / "splits.parquet"
DEFAULT_OUT = REPO_ROOT / "results" / "metrics.csv"

CSV_COLUMNS = [
    "model",
    "namespace",
    "split",
    "fmax",
    "aupr",
    "smin",
    "n_proteins",
    "timestamp",
    "threshold_fmax",
    "threshold_smin",
    "n_proteins_no_label",
    "n_terms",
    "aupr_mode",
    "metric_version",
]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="evaluation", description="Compute CAFA metrics from predictions.")
    parser.add_argument("--pred", type=Path, default=DEFAULT_PRED, help="predictions file or folder")
    parser.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    parser.add_argument("--splits", type=Path, default=DEFAULT_SPLITS)
    parser.add_argument("--namespaces", default=",".join(NAMESPACES))
    parser.add_argument("--split", choices=SPLITS, default="test")
    parser.add_argument("--aupr-mode", choices=AUPR_MODES, default="micro")
    parser.add_argument("--model-version", default=None)
    parser.add_argument("--step", type=float, default=0.01)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--markdown-out", type=Path, default=None)
    return parser


def _markdown(frame) -> str:
    columns = ["model", "namespace", "split", "fmax", "aupr", "smin", "n_proteins"]
    lines = ["| " + " | ".join(columns) + " |", "| " + " | ".join("---" for _ in columns) + " |"]
    for row in frame[columns].itertuples(index=False):
        values = []
        for name in columns:
            value = getattr(row, name)
            values.append(f"{value:.4f}" if isinstance(value, float) else str(value))
        lines.append("| " + " | ".join(values) + " |")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    namespaces = tuple(item.strip().upper() for item in args.namespaces.split(",") if item.strip())
    predictions = load_predictions(args.pred, model_version=args.model_version)
    if "namespace" not in predictions.columns:
        raise SystemExit("predictions need a 'namespace' column for the CLI")
    splits = pd.read_parquet(args.splits)
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    rows = []
    for namespace in namespaces:
        subset = predictions[predictions["namespace"].astype(str).str.upper() == namespace]
        if subset.empty:
            continue
        labels = load_labels(args.labels, namespace)
        result = evaluate(
            subset,
            labels,
            namespace,
            split=args.split,
            splits=splits,
            aupr_mode=args.aupr_mode,
            step=args.step,
        )
        result["timestamp"] = timestamp
        rows.append(result)
    if not rows:
        raise SystemExit("no predictions found for the requested namespaces")

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    new = pd.DataFrame(rows)
    if out.exists():
        old = pd.read_csv(out)
        keys = ["model", "namespace", "split"]
        merged = old.merge(new[keys], on=keys, how="left", indicator=True)
        old = merged[merged["_merge"] == "left_only"].drop(columns="_merge")
        new = pd.concat([old.reindex(columns=new.columns), new], ignore_index=True)
    new = new.reindex(columns=CSV_COLUMNS)
    new.to_csv(out, index=False)

    if args.markdown_out:
        markdown_path = Path(args.markdown_out)
        markdown_path.parent.mkdir(parents=True, exist_ok=True)
        markdown_path.write_text(_markdown(new), encoding="utf-8")

    print(json.dumps(rows, indent=2, sort_keys=True, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

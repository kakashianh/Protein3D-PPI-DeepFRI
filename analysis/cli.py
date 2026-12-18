"""Command line entry point for PPD-17 Leiden clustering."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import yaml

from .leiden import run_pipeline

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = REPO_ROOT / "analysis" / "config.yaml"
DATA_DIR = REPO_ROOT / "ingestion" / "data"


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


def _floats(value) -> tuple[float, ...]:
    if isinstance(value, str):
        value = value.split(",")
    result = tuple(float(str(item).strip()) for item in value if str(item).strip())
    if not result:
        raise ValueError("alphas must not be empty")
    return result


def build_parser(defaults: dict | None = None) -> argparse.ArgumentParser:
    defaults = defaults or {}
    parser = argparse.ArgumentParser(
        prog="analysis",
        description="Run Leiden/Louvain clustering on the PPD-15 PPI graph (PPD-17).",
    )
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--graph-root", type=Path, default=_path(defaults.get("graph_root"), REPO_ROOT / "graph" / "exports"))
    parser.add_argument("--version", default=defaults.get("version", "v1.0-demo100"))
    parser.add_argument("--namespace", default=defaults.get("namespace", "MF"))
    parser.add_argument("--alpha", type=float, default=defaults.get("alpha", 0.5))
    parser.add_argument("--resolution", type=float, default=defaults.get("resolution", 1.0))
    parser.add_argument("--seed", type=int, default=defaults.get("seed", 0))
    parser.add_argument("--n-runs", type=int, default=defaults.get("n_runs", 10))
    parser.add_argument(
        "--alphas",
        default=",".join(str(value) for value in defaults.get("alphas") or (0.0, 0.5, 1.0)),
    )
    parser.add_argument("--min-cluster-size", type=int, default=defaults.get("min_cluster_size", 3))
    parser.add_argument("--proteins", type=Path, default=_path(defaults.get("proteins"), DATA_DIR / "interim" / "proteins"))
    parser.add_argument("--labels", type=Path, default=_path(defaults.get("labels"), DATA_DIR / "processed" / "splits" / "go_annotations_filtered.parquet"))
    parser.add_argument("--orphanet", type=Path, default=_path(defaults.get("orphanet"), DATA_DIR / "interim" / "disease" / "en_product6.xml"))
    parser.add_argument("--mim2gene", type=Path, default=_path(defaults.get("mim2gene"), DATA_DIR / "interim" / "disease" / "mim2gene.txt"))
    parser.add_argument("--output-dir", type=Path, default=_path(defaults.get("output_dir"), DATA_DIR / "processed" / "clusters"))
    parser.add_argument("--results-dir", type=Path, default=_path(defaults.get("results_dir"), REPO_ROOT / "results"))
    parser.add_argument("--docs-dir", type=Path, default=_path(defaults.get("docs_dir"), REPO_ROOT / "docs"))
    parser.add_argument("--no-plot", action="store_true")
    return parser


def main(argv: list[str] | None = None) -> int:
    pre = argparse.ArgumentParser(add_help=False)
    pre.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    known, _ = pre.parse_known_args(argv)
    args = build_parser(_config_defaults(known.config)).parse_args(argv)
    result = run_pipeline(
        graph_root=args.graph_root,
        version=args.version,
        namespace=args.namespace.upper(),
        alpha=args.alpha,
        resolution=args.resolution,
        seed=args.seed,
        n_runs=args.n_runs,
        alphas=_floats(args.alphas),
        min_cluster_size=args.min_cluster_size,
        proteins_path=args.proteins,
        labels_path=args.labels,
        disease_path=args.orphanet,
        mim2gene_path=args.mim2gene,
        output_dir=args.output_dir,
        results_dir=args.results_dir,
        docs_dir=args.docs_dir,
        make_plot=not args.no_plot,
    )
    summary = {
        "metadata": result["metadata"],
        "abnormal_clusters": result["cluster_stats"].loc[
            result["cluster_stats"]["is_abnormal"],
            ["cluster_id", "size", "density", "n_disease_genes", "disease_ratio", "reason"],
        ].to_dict(orient="records"),
        "n_clusters": int(len(result["cluster_stats"])),
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0

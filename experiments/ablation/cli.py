"""Command line entry point for the PPD-19 ablation."""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import pandas as pd
import yaml

from .data import label_sets, load_positive_labels, load_split_map, select_terms
from .features import (
    NODE2VEC_DEFAULTS,
    compute_esm2_embeddings,
    compute_node2vec_embeddings,
    load_embedding_table,
)
from .report import build_report
from .runners import run_gnn_config, run_go_head_config, run_mlp_config

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = REPO_ROOT / "experiments" / "ablation" / "config.yaml"
CONFIG_IDS = ("A", "B", "C", "D")
PATH_KEYS = (
    "splits",
    "labels",
    "proteins",
    "deepfri_embeddings",
    "esm2_embeddings",
    "node2vec_embeddings",
    "graph_root",
    "go_head_models",
    "go_head_predictions",
    "gnn_predictions",
    "ablation_predictions",
    "models_dir",
    "logs_dir",
    "results_dir",
    "configs_dir",
)


def _read_yaml(path: Path) -> dict:
    with Path(path).open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle) or {}


def load_settings(path: Path = DEFAULT_CONFIG) -> dict:
    settings = _read_yaml(path)
    for key in PATH_KEYS:
        value = settings.get(key)
        if value is None:
            continue
        candidate = Path(value)
        settings[key] = candidate if candidate.is_absolute() else REPO_ROOT / candidate
    return settings


def load_configs(settings: dict) -> dict[str, dict]:
    configs = {}
    expected_version = str(settings.get("dataset_version", ""))
    for config_id in CONFIG_IDS:
        path = Path(settings["configs_dir"]) / f"{config_id}.yaml"
        if not path.is_file():
            raise FileNotFoundError(f"missing ablation config {path}")
        payload = _read_yaml(path)
        if str(payload.get("id", "")).upper() != config_id:
            raise ValueError(f"{path}: id must be {config_id}")
        version = str(payload.get("dataset_version", ""))
        if not expected_version or version != expected_version:
            raise ValueError(
                f"{path}: dataset_version {version!r} must match {expected_version!r}"
            )
        configs[config_id] = payload
    return configs


def _cached_meta(embedding_path: Path, expected: dict) -> dict | None:
    """Return the cache meta only when the file exists and matches the settings."""

    embedding_path = Path(embedding_path)
    meta_path = embedding_path.parent / "meta.json"
    if not embedding_path.is_file() or not meta_path.is_file():
        return None
    try:
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    if not isinstance(meta, dict):
        return None
    for key, value in expected.items():
        if meta.get(key) != value:
            return None
    return meta


def run_features(settings: dict, configs: dict, force: bool = False) -> dict:
    """Compute (or reuse) ESM-2 and node2vec embeddings on the demo dataset."""

    started = time.perf_counter()
    split_by_id = load_split_map(settings["splits"])

    esm2_model = str(configs["A"]["esm2_model"])
    esm2_path = Path(settings["esm2_embeddings"])
    esm2 = None if force else _cached_meta(esm2_path, {"model_name": esm2_model})
    esm2_recomputed = esm2 is None
    if esm2 is None:
        proteins = pd.read_parquet(settings["proteins"], columns=["uniprot_id", "sequence"])
        proteins["uniprot_id"] = proteins["uniprot_id"].astype(str)
        sequences = proteins[proteins["uniprot_id"].isin(set(split_by_id))].copy()
        missing = sorted(set(split_by_id) - set(sequences["uniprot_id"]))
        if missing:
            raise ValueError(f"proteins missing sequences: {', '.join(missing[:5])}")
        esm2 = compute_esm2_embeddings(sequences, esm2_path, model_name=esm2_model)

    node2vec_params = {**NODE2VEC_DEFAULTS, **(configs["C"].get("node2vec") or {})}
    node2vec_path = Path(settings["node2vec_embeddings"])
    node2vec = None if force else _cached_meta(
        node2vec_path, {"model_name": "node2vec", "params": node2vec_params}
    )
    node2vec_recomputed = node2vec is None
    if node2vec is None:
        # MF, BP and CC exports share the same PPI nodes and edges.
        export_dir = Path(settings["graph_root"]) / f"{settings['export_prefix']}-MF"
        node2vec = compute_node2vec_embeddings(
            export_dir, node2vec_path, configs["C"].get("node2vec")
        )
    return {
        "esm2": esm2,
        "node2vec": node2vec,
        "esm2_recomputed": esm2_recomputed,
        "node2vec_recomputed": node2vec_recomputed,
        "duration_seconds": round(time.perf_counter() - started, 2),
    }


def run_train(
    settings: dict,
    configs: dict,
    namespaces: tuple[str, ...],
    seeds: tuple[int, ...],
) -> dict:
    """Train/serve every configuration and seed, writing per-seed predictions."""

    started = time.perf_counter()
    split_by_id = load_split_map(settings["splits"])
    train_ids = sorted(uid for uid, split in split_by_id.items() if split == "train")
    esm2_ids, esm2_matrix = load_embedding_table(settings["esm2_embeddings"])
    node2vec_ids, node2vec_matrix = load_embedding_table(settings["node2vec_embeddings"])
    min_positives = int(settings["min_positives"])
    epochs = int(settings["epochs"])
    patience = int(settings["patience"])
    grid = settings.get("grid")
    summaries = {}

    for namespace in namespaces:
        namespace = namespace.upper()
        label_frame = load_positive_labels(settings["labels"], namespace)
        labels = label_sets(label_frame)
        terms = select_terms(label_frame, train_ids, min_positives)
        for config_id, ids, matrix in (
            ("A", esm2_ids, esm2_matrix),
            ("C", node2vec_ids, node2vec_matrix),
        ):
            summaries[f"{config_id}/{namespace}"] = run_mlp_config(
                config_id,
                str(configs[config_id]["model_version"]),
                namespace,
                ids,
                matrix,
                split_by_id,
                labels,
                terms,
                grid,
                list(seeds),
                epochs,
                patience,
                min_positives,
                settings["models_dir"],
                settings["ablation_predictions"],
                settings["logs_dir"],
            )
        summaries[f"B/{namespace}"] = run_go_head_config(
            "B",
            str(configs["B"]["model_version"]),
            namespace,
            settings["deepfri_embeddings"],
            settings["splits"],
            settings["labels"],
            settings["go_head_models"],
            Path(settings["go_head_predictions"]) / namespace / "predictions.parquet",
            split_by_id,
            list(seeds),
            settings["models_dir"],
            settings["ablation_predictions"],
            settings["logs_dir"],
        )
        gnn_settings = configs["D"]["gnn"]
        model_name = str(gnn_settings.get("model", "graphsage")).lower()
        summaries[f"D/{namespace}"] = run_gnn_config(
            "D",
            str(configs["D"]["model_version"]),
            namespace,
            settings["graph_root"],
            str(settings["export_prefix"]),
            gnn_settings,
            list(seeds),
            Path(settings["gnn_predictions"]) / model_name / namespace / "predictions.parquet",
            settings["models_dir"],
            settings["ablation_predictions"],
            settings["logs_dir"],
        )
    return {
        "runs": summaries,
        "duration_seconds": round(time.perf_counter() - started, 2),
    }


def run_report(
    settings: dict,
    configs: dict,
    namespaces: tuple[str, ...],
    seeds: tuple[int, ...],
) -> dict:
    config_list = [
        {
            "id": config_id,
            "name": configs[config_id]["name"],
            "feature": configs[config_id].get("feature", ""),
            "model": configs[config_id].get("model", ""),
        }
        for config_id in CONFIG_IDS
    ]
    return build_report(
        config_list,
        settings["ablation_predictions"],
        settings["labels"],
        settings["splits"],
        settings["results_dir"],
        namespaces=namespaces,
        seeds=seeds,
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ablation",
        description="PPD-19 ablation: sequence / structure / PPI / fusion.",
    )
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--namespaces", default=None, help="Comma-separated; default from config.yaml.")
    parser.add_argument("--seeds", default=None, help="Comma-separated; default from config.yaml.")
    commands = parser.add_subparsers(dest="command", required=True)
    features_parser = commands.add_parser("features", help="Compute ESM-2 and node2vec embeddings.")
    features_parser.add_argument(
        "--force", action="store_true", help="Recompute the ESM-2 and node2vec features."
    )
    commands.add_parser("train", help="Train/serve the 4 configurations and write predictions.")
    commands.add_parser("report", help="Evaluate predictions and write metrics/tables.")
    all_parser = commands.add_parser("all", help="features, then train, then report.")
    all_parser.add_argument(
        "--force", action="store_true", help="Recompute the ESM-2 and node2vec features."
    )
    return parser


def _parse_list(raw, fallback) -> list:
    values = fallback if raw is None else raw
    if isinstance(values, str):
        values = values.split(",")
    return [item for item in values if str(item).strip()]


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    settings = load_settings(args.config)
    configs = load_configs(settings)
    namespaces = tuple(
        str(item).strip().upper()
        for item in _parse_list(args.namespaces, settings.get("namespaces", ["MF", "BP", "CC"]))
    )
    seeds = tuple(
        int(item)
        for item in _parse_list(args.seeds, settings.get("seeds", [0, 1, 2]))
    )
    if not namespaces or not seeds:
        raise ValueError("namespaces and seeds must not be empty")
    summary: dict = {}
    if args.command in ("features", "all"):
        summary["features"] = run_features(settings, configs, force=bool(args.force))
    if args.command in ("train", "all"):
        summary["train"] = run_train(settings, configs, namespaces, seeds)
    if args.command in ("report", "all"):
        summary["report"] = run_report(settings, configs, namespaces, seeds)
    print(json.dumps(summary, indent=2, sort_keys=True, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

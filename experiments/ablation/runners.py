"""Run configurations A/C (MLP), B (PPD-13 GO head) and D (PPD-16 GraphSAGE) per seed."""

from __future__ import annotations

import csv
import json
import time
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pandas as pd

from evaluation import load_predictions
from gnn.data import load_dataset as load_gnn_dataset
from gnn.model import predict_scores as gnn_predict_scores
from gnn.model import save_checkpoint as save_gnn_checkpoint
from gnn.train import TrainConfig as GnnConfig
from gnn.train import train_one as train_gnn_one
from go_head.dataset import build_dataset as build_go_head_dataset
from go_head.dataset import load_embeddings as load_deepfri_embeddings
from go_head.dataset import load_label_encoder
from go_head.model import predict_scores as mlp_predict_scores
from go_head.model import save_checkpoint as save_mlp_checkpoint
from go_head.train import DEFAULT_GRID, grid_configs
from go_head.train import TrainConfig as MlpConfig
from go_head.train import train_one as train_mlp_one

from .data import build_mlp_dataset, prediction_frame, predictions_path, save_predictions


def _write_json(path: Path, payload: dict) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")


def _mean_std(values: list[float]) -> tuple[float | None, float | None]:
    clean = [float(value) for value in values if np.isfinite(value)]
    if not clean:
        return None, None
    return round(float(np.mean(clean)), 6), round(float(np.std(clean)), 6)


def _best_seed(runs: list[dict]) -> dict:
    """First seed with the highest val Fmax (same tie rule as PPD-13/PPD-16)."""

    best = runs[0]
    for run in runs[1:]:
        if run["val_fmax"] > best["val_fmax"]:
            best = run
    return best


def compare_predictions(left: pd.DataFrame, right: pd.DataFrame) -> float:
    """Max absolute score difference between two prediction tables with the same keys."""

    merged = left[["uniprot_id", "go_id", "score"]].merge(
        right[["uniprot_id", "go_id", "score"]],
        on=["uniprot_id", "go_id"],
        suffixes=("_left", "_right"),
    )
    if len(merged) != len(left) or len(merged) != len(right):
        raise ValueError("prediction keys differ between the two tables")
    if merged.empty:
        return 0.0
    return float(np.max(np.abs(merged["score_left"] - merged["score_right"])))


def _write_grid(path: Path, rows: list[dict]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def run_mlp_config(
    config_id: str,
    model_version: str,
    namespace: str,
    ids: list[str],
    matrix: np.ndarray,
    split_by_id: dict[str, str],
    labels: dict[str, set[str]],
    terms: list[str],
    grid: dict | None,
    seeds: list[int],
    epochs: int,
    patience: int,
    min_positives: int,
    models_dir: Path,
    predictions_dir: Path,
    logs_dir: Path,
) -> dict:
    """Grid on val with the first seed, then train every seed of the best config."""

    started = time.perf_counter()
    namespace = namespace.upper()
    config_id = config_id.upper()
    if not seeds:
        raise ValueError("seeds must not be empty")
    dataset = build_mlp_dataset(
        ids, matrix, split_by_id, labels, terms, namespace, min_positives=min_positives
    )
    log_dir = Path(logs_dir) / config_id / namespace
    grid_rows = []
    best_config = None
    best_value = -1.0
    for config in grid_configs(grid or DEFAULT_GRID, epochs, patience):
        run = train_mlp_one(dataset, config, seed=seeds[0])
        grid_rows.append(
            {
                "hidden": config.hidden,
                "dropout": config.dropout,
                "lr": config.lr,
                "val_fmax": run["val_fmax"],
                "best_epoch": run["best_epoch"],
            }
        )
        if run["val_fmax"] > best_value:
            best_value, best_config = run["val_fmax"], config
    _write_grid(log_dir / "grid_results.csv", grid_rows)

    runs = []
    for seed in seeds:
        run = train_mlp_one(
            dataset,
            best_config,
            seed=seed,
            log_path=log_dir / f"train_seed{seed}.csv",
        )
        scores = mlp_predict_scores(run["model"], matrix)
        frame = prediction_frame(ids, dataset.terms, scores, namespace, split_by_id, model_version)
        save_predictions(frame, predictions_path(predictions_dir, config_id, namespace, seed))
        runs.append(run)
    best_run = _best_seed(runs)

    meta = {
        "config": config_id,
        "model_version": model_version,
        "namespace": namespace,
        "dim": dataset.dim,
        "hidden": best_config.hidden,
        "dropout": best_config.dropout,
        "lr": best_config.lr,
        "min_positives": min_positives,
        "terms": dataset.terms,
        "seed": best_run["seed"],
        "val_fmax": best_run["val_fmax"],
    }
    model_dir = Path(models_dir) / config_id / namespace
    save_mlp_checkpoint(model_dir / "checkpoint.pt", best_run["model"], meta)
    val_mean, val_std = _mean_std([run["val_fmax"] for run in runs])
    summary = {
        "config": config_id,
        "model_version": model_version,
        "namespace": namespace,
        "dim": dataset.dim,
        "n_train": int(dataset.mask("train").sum()),
        "n_val": int(dataset.mask("val").sum()),
        "n_terms": len(dataset.terms),
        "terms": dataset.terms,
        "min_positives": min_positives,
        "best_config": asdict(best_config),
        "seeds": [
            {
                "seed": run["seed"],
                "val_fmax": run["val_fmax"],
                "best_epoch": run["best_epoch"],
                "epochs_run": run["epochs_run"],
            }
            for run in runs
        ],
        "best_seed": best_run["seed"],
        "val_fmax_mean": val_mean,
        "val_fmax_std": val_std,
        "duration_seconds": round(time.perf_counter() - started, 2),
    }
    for target in (model_dir / "metrics.json", log_dir / "metrics.json"):
        _write_json(target, summary)
    return summary


def run_go_head_config(
    config_id: str,
    model_version: str,
    namespace: str,
    embeddings_path: Path,
    splits_path: Path,
    labels_path: Path,
    go_head_models_dir: Path,
    stored_predictions: Path,
    split_by_id: dict[str, str],
    seeds: list[int],
    models_dir: Path,
    predictions_dir: Path,
    logs_dir: Path,
) -> dict:
    """Retrain the PPD-13 best config on every seed and cross-check with its predictions."""

    started = time.perf_counter()
    namespace = namespace.upper()
    config_id = config_id.upper()
    if not seeds:
        raise ValueError("seeds must not be empty")
    saved = json.loads((Path(go_head_models_dir) / namespace / "metrics.json").read_text(encoding="utf-8"))
    train_config = MlpConfig(**saved["best_config"])
    dataset = build_go_head_dataset(
        embeddings_path,
        splits_path,
        labels_path,
        namespace,
        min_positives=int(saved["min_positives"]),
        allowed_splits=("train", "val"),
    )
    saved_terms = load_label_encoder(Path(go_head_models_dir) / namespace / "label_encoder.json")
    if list(dataset.terms) != [str(term) for term in saved_terms]:
        raise ValueError(f"{config_id}/{namespace}: GO terms differ from the PPD-13 checkpoint")
    ids, matrix = load_deepfri_embeddings(embeddings_path, namespace)
    log_dir = Path(logs_dir) / config_id / namespace

    runs = []
    frames = {}
    for seed in seeds:
        run = train_mlp_one(
            dataset, train_config, seed=seed, log_path=log_dir / f"train_seed{seed}.csv"
        )
        scores = mlp_predict_scores(run["model"], matrix)
        frame = prediction_frame(ids, dataset.terms, scores, namespace, split_by_id, model_version)
        save_predictions(frame, predictions_path(predictions_dir, config_id, namespace, seed))
        runs.append(run)
        frames[seed] = frame
    best_run = _best_seed(runs)

    stored = load_predictions(stored_predictions)
    diff = compare_predictions(frames[best_run["seed"]], stored)
    if diff > 1e-5:
        raise ValueError(
            f"{config_id}/{namespace}: retrained PPD-13 predictions differ from the stored file "
            f"(max abs diff {diff:.3g})"
        )

    meta = {
        "config": config_id,
        "model_version": model_version,
        "namespace": namespace,
        "dim": dataset.dim,
        "hidden": train_config.hidden,
        "dropout": train_config.dropout,
        "lr": train_config.lr,
        "min_positives": int(saved["min_positives"]),
        "terms": dataset.terms,
        "seed": best_run["seed"],
        "val_fmax": best_run["val_fmax"],
    }
    model_dir = Path(models_dir) / config_id / namespace
    save_mlp_checkpoint(model_dir / "checkpoint.pt", best_run["model"], meta)
    val_mean, val_std = _mean_std([run["val_fmax"] for run in runs])
    summary = {
        "config": config_id,
        "model_version": model_version,
        "namespace": namespace,
        "dim": dataset.dim,
        "n_train": int(dataset.mask("train").sum()),
        "n_val": int(dataset.mask("val").sum()),
        "n_terms": len(dataset.terms),
        "terms": dataset.terms,
        "min_positives": int(saved["min_positives"]),
        "best_config": asdict(train_config),
        "source": "PPD-13 checkpoint configuration",
        "seeds": [
            {
                "seed": run["seed"],
                "val_fmax": run["val_fmax"],
                "best_epoch": run["best_epoch"],
                "epochs_run": run["epochs_run"],
            }
            for run in runs
        ],
        "best_seed": best_run["seed"],
        "val_fmax_mean": val_mean,
        "val_fmax_std": val_std,
        "cross_check_max_abs_diff": round(diff, 8),
        "duration_seconds": round(time.perf_counter() - started, 2),
    }
    for target in (model_dir / "metrics.json", log_dir / "metrics.json"):
        _write_json(target, summary)
    return summary


def run_gnn_config(
    config_id: str,
    model_version: str,
    namespace: str,
    graph_root: Path,
    prefix: str,
    settings: dict,
    seeds: list[int],
    stored_predictions: Path,
    models_dir: Path,
    predictions_dir: Path,
    logs_dir: Path,
) -> dict:
    """Retrain the PPD-16 GraphSAGE model on every seed and cross-check its predictions."""

    started = time.perf_counter()
    namespace = namespace.upper()
    config_id = config_id.upper()
    if not seeds:
        raise ValueError("seeds must not be empty")
    model_name = str(settings.get("model", "graphsage")).lower()
    train_config = GnnConfig(
        hidden=int(settings["hidden"]),
        dropout=float(settings["dropout"]),
        lr=float(settings["lr"]),
        epochs=int(settings["epochs"]),
        patience=int(settings["patience"]),
        weight_decay=float(settings["weight_decay"]),
        heads=int(settings["heads"]),
        pos_weight_cap=float(settings["pos_weight_cap"]),
    )
    min_positives = int(settings.get("min_positives", 3))
    dataset, _, node_index = load_gnn_dataset(graph_root, prefix, namespace, min_positives=min_positives)
    ids = [str(value) for value in node_index["uniprot_id"]]
    split_by_id = dict(zip(ids, node_index["split"].astype(str)))
    log_dir = Path(logs_dir) / config_id / namespace

    runs = []
    frames = {}
    for seed in seeds:
        run = train_gnn_one(
            dataset,
            model_name,
            train_config,
            seed=seed,
            log_path=log_dir / f"train_seed{seed}.csv",
        )
        scores = gnn_predict_scores(run["model"], dataset.x, dataset.edge_index)
        frame = prediction_frame(ids, dataset.terms, scores, namespace, split_by_id, model_version)
        save_predictions(frame, predictions_path(predictions_dir, config_id, namespace, seed))
        runs.append(run)
        frames[seed] = frame
    best_run = _best_seed(runs)

    stored = load_predictions(stored_predictions)
    diff = compare_predictions(frames[best_run["seed"]], stored)
    if diff > 1e-5:
        raise ValueError(
            f"{config_id}/{namespace}: retrained PPD-16 predictions differ from the stored file "
            f"(max abs diff {diff:.3g})"
        )

    model_dir = Path(models_dir) / config_id / namespace
    meta_out = {
        "config": config_id,
        "model_version": model_version,
        "namespace": namespace,
        "model": model_name,
        "dim": dataset.dim,
        "hidden": train_config.hidden,
        "dropout": train_config.dropout,
        "lr": train_config.lr,
        "heads": train_config.heads,
        "min_positives": min_positives,
        "terms": dataset.terms,
        "seed": best_run["seed"],
        "val_fmax": best_run["val_fmax"],
    }
    save_gnn_checkpoint(model_dir / "checkpoint.pt", best_run["model"], meta_out)
    val_mean, val_std = _mean_std([run["val_fmax"] for run in runs])
    summary = {
        "config": config_id,
        "model_version": model_version,
        "namespace": namespace,
        "model": model_name,
        "dim": dataset.dim,
        "n_nodes": dataset.num_nodes,
        "n_undirected_edges": dataset.num_undirected_edges,
        "n_train": int(dataset.train_mask.sum()),
        "n_val": int(dataset.val_mask.sum()),
        "n_test": int(dataset.test_mask.sum()),
        "n_terms": len(dataset.terms),
        "terms": dataset.terms,
        "min_positives": min_positives,
        "best_config": asdict(train_config),
        "source": "PPD-16 checkpoint configuration",
        "seeds": [
            {
                "seed": run["seed"],
                "val_fmax": run["val_fmax"],
                "best_epoch": run["best_epoch"],
                "epochs_run": run["epochs_run"],
            }
            for run in runs
        ],
        "best_seed": best_run["seed"],
        "val_fmax_mean": val_mean,
        "val_fmax_std": val_std,
        "cross_check_max_abs_diff": round(diff, 8),
        "duration_seconds": round(time.perf_counter() - started, 2),
    }
    for target in (model_dir / "metrics.json", log_dir / "metrics.json"):
        _write_json(target, summary)
    return summary

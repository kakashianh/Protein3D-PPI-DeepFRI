"""Train GraphSAGE/GAT on the exported PPI graph (PPD-16)."""

from __future__ import annotations

import copy
import csv
import json
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import torch
from torch import nn

from evaluation.metrics import evaluate_matrices, fmax

from .data import GraphDataset, load_dataset
from .model import build_model, model_version, predict_scores, save_checkpoint

DEFAULT_MODELS = ("graphsage", "gat")
EPOCHS = 200
PATIENCE = 20
HIDDEN = 128
DROPOUT = 0.2
LR = 1e-3
WEIGHT_DECAY = 1e-5
HEADS = 4
POS_WEIGHT_CAP = 20.0


@dataclass
class TrainConfig:
    hidden: int = HIDDEN
    dropout: float = DROPOUT
    lr: float = LR
    epochs: int = EPOCHS
    patience: int = PATIENCE
    weight_decay: float = WEIGHT_DECAY
    heads: int = HEADS
    pos_weight_cap: float = POS_WEIGHT_CAP

    def __post_init__(self) -> None:
        if self.hidden < 1:
            raise ValueError(f"hidden must be at least 1, got {self.hidden}")
        if self.epochs < 1:
            raise ValueError(f"epochs must be at least 1, got {self.epochs}")
        if self.patience < 1:
            raise ValueError(f"patience must be at least 1, got {self.patience}")
        if self.lr <= 0:
            raise ValueError(f"lr must be positive, got {self.lr}")
        if self.weight_decay < 0:
            raise ValueError(f"weight_decay must not be negative, got {self.weight_decay}")
        if not 0 <= self.dropout < 1:
            raise ValueError(f"dropout must be in [0, 1), got {self.dropout}")
        if self.heads < 1:
            raise ValueError(f"heads must be at least 1, got {self.heads}")
        if self.pos_weight_cap < 1:
            raise ValueError(f"pos_weight_cap must be at least 1, got {self.pos_weight_cap}")


def set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)


def pos_weights(y_train: np.ndarray, cap: float = POS_WEIGHT_CAP) -> np.ndarray:
    """`negatives / positives` per term, clipped to [1, cap]; 1 without positives."""
    positives = y_train.sum(axis=0)
    negatives = len(y_train) - positives
    with np.errstate(divide="ignore", invalid="ignore"):
        weight = np.where(positives > 0, negatives / positives, 1.0)
    return np.clip(weight, 1.0, cap).astype(np.float32)


def train_one(
    dataset: GraphDataset,
    model_name: str,
    config: TrainConfig,
    seed: int = 0,
    log_path: Path | None = None,
) -> dict:
    """Train one model. Train mask gives the loss; val Fmax selects the epoch."""
    if not bool(dataset.train_mask.any()) or not bool(dataset.val_mask.any()):
        raise ValueError(f"{dataset.namespace}: train or val split is empty")
    if not dataset.terms:
        raise ValueError(f"{dataset.namespace}: no GO term selected")

    set_seed(seed)
    model = build_model(
        model_name, dataset.dim, config.hidden, len(dataset.terms), config.dropout, config.heads
    )
    y_train = dataset.y[dataset.train_mask].numpy()
    y_val = dataset.y[dataset.val_mask].numpy().astype(bool)
    weights = torch.from_numpy(pos_weights(y_train, config.pos_weight_cap))
    criterion = nn.BCEWithLogitsLoss(pos_weight=weights)
    optimizer = torch.optim.Adam(model.parameters(), lr=config.lr, weight_decay=config.weight_decay)

    best_fmax = -1.0
    best_epoch = 0
    best_state = copy.deepcopy(model.state_dict())
    stale = 0
    rows = []
    for epoch in range(1, config.epochs + 1):
        model.train()
        optimizer.zero_grad()
        logits = model(dataset.x, dataset.edge_index)
        loss = criterion(logits[dataset.train_mask], dataset.y[dataset.train_mask])
        loss.backward()
        optimizer.step()

        model.eval()
        with torch.no_grad():
            val_scores = torch.sigmoid(model(dataset.x, dataset.edge_index)[dataset.val_mask])
        f1, threshold = fmax(y_val, val_scores.numpy())
        if not np.isfinite(f1):
            f1 = 0.0
        rows.append(
            {
                "epoch": epoch,
                "train_loss": round(float(loss.item()), 6),
                "val_fmax": round(float(f1), 6),
                "val_threshold": round(float(threshold), 4) if np.isfinite(threshold) else 0.0,
            }
        )
        if f1 > best_fmax:
            best_fmax, best_epoch, stale = float(f1), epoch, 0
            best_state = copy.deepcopy(model.state_dict())
        else:
            stale += 1
            if stale >= config.patience:
                break

    model.load_state_dict(best_state)
    model.eval()
    if log_path is not None:
        log_path = Path(log_path)
        log_path.parent.mkdir(parents=True, exist_ok=True)
        with log_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
    return {
        "model": model,
        "config": config,
        "seed": seed,
        "val_fmax": round(best_fmax, 6),
        "best_epoch": best_epoch,
        "epochs_run": len(rows),
        "history": rows,
    }


def _test_metrics(dataset: GraphDataset, model: nn.Module) -> dict:
    """Report test metrics on model terms; never used to pick the epoch or seed."""
    empty = {"test_fmax": float("nan"), "test_aupr": float("nan"), "test_smin": float("nan")}
    if not bool(dataset.test_mask.any()):
        return empty
    scores = predict_scores(model, dataset.x, dataset.edge_index)
    y_test = dataset.y[dataset.test_mask].numpy().astype(bool)
    if not y_test.any():
        return empty
    metrics = evaluate_matrices(y_test, scores[dataset.test_mask.numpy()], aupr_mode="micro")
    return {
        "test_fmax": round(float(metrics["fmax"]), 6),
        "test_aupr": round(float(metrics["aupr"]), 6),
        "test_smin": round(float(metrics["smin"]), 6),
    }


def _mean_std(values: list[float]) -> tuple[float | None, float | None]:
    clean = [value for value in values if np.isfinite(value)]
    if not clean:
        return None, None
    return round(float(np.mean(clean)), 6), round(float(np.std(clean)), 6)


def train_namespace(
    dataset: GraphDataset,
    model_name: str,
    config: TrainConfig,
    seeds: list[int],
    models_dir: Path,
    logs_dir: Path,
    min_positives: int = 3,
) -> dict:
    """Train all seeds, keep the best val seed, save checkpoint and metrics."""
    started = time.perf_counter()
    model_name = model_name.lower()
    version = model_version(model_name)
    if not seeds:
        raise ValueError("seeds must not be empty")
    log_dir = Path(logs_dir) / model_name / dataset.namespace

    runs = []
    for seed in seeds:
        run = train_one(
            dataset,
            model_name,
            config,
            seed=seed,
            log_path=log_dir / f"train_seed{seed}.csv",
        )
        runs.append(run)
    best_run = max(runs, key=lambda item: item["val_fmax"])

    seed_rows = []
    for run in runs:
        test = _test_metrics(dataset, run["model"])
        seed_rows.append(
            {
                "seed": run["seed"],
                "val_fmax": run["val_fmax"],
                "best_epoch": run["best_epoch"],
                "epochs_run": run["epochs_run"],
                **test,
            }
        )
    val_mean, val_std = _mean_std([row["val_fmax"] for row in seed_rows])
    test_fmax_mean, test_fmax_std = _mean_std([row["test_fmax"] for row in seed_rows])
    test_aupr_mean, test_aupr_std = _mean_std([row["test_aupr"] for row in seed_rows])
    test_smin_mean, test_smin_std = _mean_std([row["test_smin"] for row in seed_rows])

    meta = {
        "model": model_name,
        "model_version": version,
        "namespace": dataset.namespace,
        "dim": dataset.dim,
        "hidden": config.hidden,
        "dropout": config.dropout,
        "lr": config.lr,
        "weight_decay": config.weight_decay,
        "heads": config.heads,
        "epochs": config.epochs,
        "patience": config.patience,
        "pos_weight_cap": config.pos_weight_cap,
        "min_positives": min_positives,
        "terms": dataset.terms,
        "seed": best_run["seed"],
        "val_fmax": best_run["val_fmax"],
        "best_epoch": best_run["best_epoch"],
    }
    model_dir = Path(models_dir) / model_name / dataset.namespace
    save_checkpoint(model_dir / "checkpoint.pt", best_run["model"], meta)
    (model_dir / "label_encoder.json").write_text(
        json.dumps(
            {
                "namespace": dataset.namespace,
                "model": model_name,
                "terms": {term: index for index, term in enumerate(dataset.terms)},
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    summary = {
        "model": model_name,
        "model_version": version,
        "namespace": dataset.namespace,
        "dim": dataset.dim,
        "n_nodes": dataset.num_nodes,
        "n_undirected_edges": dataset.num_undirected_edges,
        "n_train": int(dataset.train_mask.sum()),
        "n_val": int(dataset.val_mask.sum()),
        "n_test": int(dataset.test_mask.sum()),
        "min_positives": min_positives,
        "n_terms_all": len(dataset.all_terms),
        "n_terms": len(dataset.terms),
        "config": asdict(config),
        "seeds": seed_rows,
        "best_seed": best_run["seed"],
        "val_fmax_mean": val_mean,
        "val_fmax_std": val_std,
        "test_fmax_mean": test_fmax_mean,
        "test_fmax_std": test_fmax_std,
        "test_aupr_mean": test_aupr_mean,
        "test_aupr_std": test_aupr_std,
        "test_smin_mean": test_smin_mean,
        "test_smin_std": test_smin_std,
        "duration_seconds": round(time.perf_counter() - started, 2),
    }
    for target in (model_dir / "metrics.json", log_dir / "metrics.json"):
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(summary, indent=2, sort_keys=True), encoding="utf-8")
    return summary


def run_training(
    graph_root: Path,
    prefix: str,
    models_dir: Path,
    logs_dir: Path,
    namespaces: tuple[str, ...] = ("MF", "BP", "CC"),
    models: tuple[str, ...] = DEFAULT_MODELS,
    seeds: tuple[int, ...] = (0, 1, 2),
    min_positives: int = 3,
    config: TrainConfig | None = None,
) -> dict:
    config = config or TrainConfig()
    started = time.perf_counter()
    results = {}
    for namespace in namespaces:
        dataset, _, _ = load_dataset(graph_root, prefix, namespace, min_positives=min_positives)
        for model_name in models:
            key = f"{model_name.lower()}/{namespace.upper()}"
            results[key] = train_namespace(
                dataset,
                model_name,
                config,
                list(seeds),
                Path(models_dir),
                Path(logs_dir),
                min_positives=min_positives,
            )
    return {
        "runs": results,
        "duration_seconds": round(time.perf_counter() - started, 2),
    }

"""Train the GO head: small grid on val, then several seeds of the best config."""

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

from .dataset import NamespaceDataset, build_dataset, save_label_encoder
from .metrics import fmax
from .model import GoHead, predict_scores, save_checkpoint

MODEL_VERSION = "go-head-mlp-0.1"
WEIGHT_DECAY = 1e-5
EPOCHS = 200
PATIENCE = 20
POS_WEIGHT_CAP = 20.0


@dataclass
class TrainConfig:
    hidden: int = 512
    dropout: float = 0.2
    lr: float = 1e-3
    epochs: int = EPOCHS
    patience: int = PATIENCE
    weight_decay: float = WEIGHT_DECAY
    pos_weight_cap: float = POS_WEIGHT_CAP


def set_seed(seed: int) -> torch.Generator:
    np.random.seed(seed)
    torch.manual_seed(seed)
    generator = torch.Generator()
    generator.manual_seed(seed)
    return generator


def pos_weights(y_train: np.ndarray, cap: float = POS_WEIGHT_CAP) -> np.ndarray:
    """``negatives / positives`` per term, clipped; 1 for terms without positives."""

    positives = y_train.sum(axis=0)
    negatives = len(y_train) - positives
    with np.errstate(divide="ignore", invalid="ignore"):
        weight = np.where(positives > 0, negatives / positives, 1.0)
    return np.clip(weight, 1.0, cap).astype(np.float32)


def train_one(
    dataset: NamespaceDataset,
    config: TrainConfig,
    seed: int = 0,
    log_path: Path | None = None,
) -> dict:
    """Train one model. Validation Fmax picks the best epoch and stops early."""

    train_mask = dataset.mask("train")
    val_mask = dataset.mask("val")
    if not train_mask.any() or not val_mask.any():
        raise ValueError(f"{dataset.namespace}: train or val split is empty")
    if not dataset.terms:
        raise ValueError(f"{dataset.namespace}: no GO term has enough train positives")

    generator = set_seed(seed)
    x_train = torch.from_numpy(dataset.X[train_mask])
    y_train = torch.from_numpy(dataset.y[train_mask])
    x_val = torch.from_numpy(dataset.X[val_mask])
    y_val = dataset.y[val_mask]

    model = GoHead(dataset.dim, config.hidden, len(dataset.terms), config.dropout)
    weights = torch.from_numpy(pos_weights(dataset.y[train_mask], config.pos_weight_cap))
    criterion = nn.BCEWithLogitsLoss(pos_weight=weights)
    optimizer = torch.optim.Adam(model.parameters(), lr=config.lr, weight_decay=config.weight_decay)

    best_fmax = 0.0
    best_epoch = 0
    best_state = copy.deepcopy(model.state_dict())
    stale = 0
    history = []
    rows = []

    for epoch in range(1, config.epochs + 1):
        model.train()
        order = torch.randperm(len(x_train), generator=generator)
        optimizer.zero_grad()
        loss = criterion(model(x_train[order]), y_train[order])
        loss.backward()
        optimizer.step()

        model.eval()
        with torch.no_grad():
            val_scores = torch.sigmoid(model(x_val)).numpy()
        f1, threshold = fmax(y_val, val_scores)
        current = {
            "epoch": epoch,
            "train_loss": round(float(loss.item()), 6),
            "val_fmax": round(f1, 6),
            "val_threshold": round(threshold, 4),
        }
        history.append(current)
        rows.append(current)
        if f1 > best_fmax:
            best_fmax, best_epoch, stale = f1, epoch, 0
            best_state = copy.deepcopy(model.state_dict())
        else:
            stale += 1
            if stale >= config.patience:
                break

    model.load_state_dict(best_state)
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
        "history": history,
    }


def grid_configs(grid: dict, epochs: int, patience: int) -> list[TrainConfig]:
    configs = []
    for hidden in grid["hidden"]:
        for dropout in grid["dropout"]:
            for lr in grid["lr"]:
                configs.append(
                    TrainConfig(
                        hidden=int(hidden),
                        dropout=float(dropout),
                        lr=float(lr),
                        epochs=epochs,
                        patience=patience,
                    )
                )
    if not configs:
        raise ValueError("grid must define hidden, dropout and lr")
    return configs


def train_namespace(
    dataset: NamespaceDataset,
    configs: list[TrainConfig],
    seeds: list[int],
    models_dir: Path,
    logs_dir: Path,
    model_version: str = MODEL_VERSION,
) -> dict:
    """Grid search with the first seed, then all seeds with the best config.

    Test split is not part of ``dataset``, so it never touches selection.
    """

    started = time.perf_counter()
    namespace_dir = Path(models_dir) / dataset.namespace
    log_dir = Path(logs_dir) / dataset.namespace
    log_dir.mkdir(parents=True, exist_ok=True)

    grid_rows = []
    best_result = None
    best_config = None
    for index, config in enumerate(configs):
        run = train_one(dataset, config)
        grid_rows.append(
            {
                "hidden": config.hidden,
                "dropout": config.dropout,
                "lr": config.lr,
                "val_fmax": run["val_fmax"],
                "best_epoch": run["best_epoch"],
            }
        )
        if best_result is None or run["val_fmax"] > best_result["val_fmax"]:
            best_result = run
            best_config = config
    with (log_dir / "grid_results.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(grid_rows[0].keys()))
        writer.writeheader()
        writer.writerows(grid_rows)

    seed_runs = []
    for seed in seeds:
        run = train_one(dataset, best_config, seed=seed, log_path=log_dir / f"train_seed{seed}.csv")
        seed_runs.append(run)
    best_run = max(seed_runs, key=lambda item: item["val_fmax"])

    meta = {
        "model_version": model_version,
        "namespace": dataset.namespace,
        "dim": dataset.dim,
        "hidden": best_config.hidden,
        "dropout": best_config.dropout,
        "lr": best_config.lr,
        "min_positives": dataset.min_positives,
        "terms": dataset.terms,
        "seed": best_run["seed"],
        "val_fmax": best_run["val_fmax"],
    }
    save_label_encoder(namespace_dir / "label_encoder.json", dataset)
    save_checkpoint(namespace_dir / "checkpoint.pt", best_run["model"], meta)

    values = [run["val_fmax"] for run in seed_runs]
    summary = {
        "model_version": model_version,
        "namespace": dataset.namespace,
        "dim": dataset.dim,
        "min_positives": dataset.min_positives,
        "n_train": int(dataset.mask("train").sum()),
        "n_val": int(dataset.mask("val").sum()),
        "n_terms": len(dataset.terms),
        "n_train_positives": int(dataset.y[dataset.mask("train")].sum()),
        "best_config": asdict(best_config),
        "val_fmax_grid_best": best_result["val_fmax"],
        "val_fmax_mean": round(float(np.mean(values)), 6),
        "val_fmax_std": round(float(np.std(values)), 6),
        "seeds": [
            {"seed": run["seed"], "val_fmax": run["val_fmax"], "best_epoch": run["best_epoch"]}
            for run in seed_runs
        ],
        "best_seed": best_run["seed"],
        "duration_seconds": round(time.perf_counter() - started, 2),
    }
    for target in (namespace_dir / "metrics.json", log_dir / "metrics.json"):
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(summary, indent=2, sort_keys=True), encoding="utf-8")
    return summary


def run_training(
    embeddings_path: Path,
    splits_path: Path,
    labels_path: Path,
    models_dir: Path,
    logs_dir: Path,
    namespaces: tuple[str, ...] = ("MF", "BP", "CC"),
    min_positives: int = 3,
    seeds: tuple[int, ...] = (0, 1, 2),
    epochs: int = EPOCHS,
    patience: int = PATIENCE,
    grid: dict | None = None,
    model_version: str = MODEL_VERSION,
) -> dict:
    grid = grid or {"hidden": [256, 512], "dropout": [0.2, 0.5], "lr": [1e-3, 5e-4]}
    configs = grid_configs(grid, epochs, patience)
    started = time.perf_counter()
    results = {}
    for namespace in namespaces:
        dataset = build_dataset(
            embeddings_path,
            splits_path,
            labels_path,
            namespace,
            min_positives=min_positives,
            allowed_splits=("train", "val"),
        )
        results[namespace] = train_namespace(
            dataset,
            configs,
            list(seeds),
            Path(models_dir),
            Path(logs_dir),
            model_version=model_version,
        )
    return {
        "model_version": model_version,
        "namespaces": results,
        "duration_seconds": round(time.perf_counter() - started, 2),
    }

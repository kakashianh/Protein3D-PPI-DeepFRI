"""Protein toxicity prediction from UniProt toxin labels and ESM-2 features (PPD-22)."""

from __future__ import annotations

import copy
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch import nn

from .common import REPO_ROOT, ensure_dir, fetch_uniprot_tsv, write_json
from .metrics import binary_metrics

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
LABEL_COLUMNS = ["uniprot_id", "sequence", "label"]
MODEL_VERSION = "toxicity-mlp-0.1"
POS_WEIGHT_CAP = 20.0


class ToxicityMLP(nn.Module):
    """Small binary classifier on a frozen protein embedding."""

    def __init__(self, dim: int, hidden: int, dropout: float):
        super().__init__()
        if dim < 1 or hidden < 1:
            raise ValueError(f"dim and hidden must be positive, got {dim} and {hidden}")
        if not 0.0 <= dropout < 1.0:
            raise ValueError(f"dropout must be in [0, 1), got {dropout}")
        self.net = nn.Sequential(
            nn.Linear(dim, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, 1),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.net(x).squeeze(-1)


def filter_sequences(frame: pd.DataFrame, min_len: int = 35, max_len: int = 600) -> pd.DataFrame:
    """Keep valid standard-amino-acid sequences inside the length range."""

    for column in ("uniprot_id", "sequence"):
        if column not in frame.columns:
            raise ValueError(f"frame has no '{column}' column")
    if min_len < 1 or max_len < min_len:
        raise ValueError(f"invalid length range [{min_len}, {max_len}]")
    cleaned = frame[["uniprot_id", "sequence"]].copy()
    cleaned["uniprot_id"] = cleaned["uniprot_id"].astype(str).str.strip()
    cleaned["sequence"] = cleaned["sequence"].astype(str).str.upper().str.replace(r"\s+", "", regex=True)
    keep = cleaned["uniprot_id"].ne("") & cleaned["sequence"].map(
        lambda seq: min_len <= len(seq) <= max_len and set(seq) <= STANDARD_AA
    )
    cleaned = cleaned[keep].drop_duplicates("uniprot_id", keep="first")
    if cleaned.empty:
        raise ValueError("no valid sequence left after filtering")
    return cleaned.reset_index(drop=True)


def fetch_toxicity_labels(settings: dict, force: bool = False, session=None) -> pd.DataFrame:
    """Download UniProt toxin (KW-0800) positives and non-toxin negatives."""

    tox = settings.get("toxicity") or {}
    ext_dir = ensure_dir(settings["paths"]["external_dir"] / "toxicity")
    labels_path = ext_dir / "labels.parquet"
    if labels_path.is_file() and not force:
        frame = pd.read_parquet(labels_path)
        if list(frame.columns) != LABEL_COLUMNS or frame.empty:
            raise ValueError(f"stored labels {labels_path} have an unexpected format")
        if frame["label"].nunique() < 2:
            raise ValueError("stored labels need both toxic and non-toxic rows")
        return frame

    fields = str(tox.get("uniprot_fields", "accession,sequence"))
    min_len = int(tox.get("min_length", 35))
    max_len = int(tox.get("max_length", 600))
    positives = fetch_uniprot_tsv(
        str(tox["positive_query"]), fields, int(tox["n_positive"]), session=session
    )
    negatives = fetch_uniprot_tsv(
        str(tox["negative_query"]), fields, int(tox["n_negative"]), session=session
    )

    def _frame(rows: list[dict], label: int) -> pd.DataFrame:
        return filter_sequences(
            pd.DataFrame(
                {"uniprot_id": [row["Entry"] for row in rows], "sequence": [row["Sequence"] for row in rows]}
            ),
            min_len,
            max_len,
        ).assign(label=label)

    positive_frame = _frame(positives, 1)
    negative_frame = _frame(negatives, 0)
    negative_frame = negative_frame[~negative_frame["uniprot_id"].isin(set(positive_frame["uniprot_id"]))]
    frame = pd.concat([positive_frame, negative_frame], ignore_index=True).sort_values("uniprot_id")
    frame = frame.reset_index(drop=True)
    if frame["label"].nunique() < 2:
        raise ValueError("toxicity labels need both toxic and non-toxic rows")
    ensure_dir(labels_path.parent)
    frame.to_parquet(labels_path, index=False)
    write_json(
        ext_dir / "manifest.json",
        {
            "downloaded_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "positive_query": str(tox["positive_query"]),
            "negative_query": str(tox["negative_query"]),
            "n_positive": int((frame["label"] == 1).sum()),
            "n_negative": int((frame["label"] == 0).sum()),
            "min_length": min_len,
            "max_length": max_len,
        },
    )
    return frame


def _split_sizes(total: int, val_fraction: float, test_fraction: float) -> tuple[int, int]:
    n_val = max(1, int(round(total * val_fraction)))
    n_test = max(1, int(round(total * test_fraction)))
    while n_val + n_test >= total:
        if n_test > 1:
            n_test -= 1
        elif n_val > 1:
            n_val -= 1
        else:
            raise ValueError("not enough samples for train/val/test")
    return n_val, n_test


def split_labels(
    frame: pd.DataFrame, val_fraction: float, test_fraction: float, seed: int = 0
) -> pd.DataFrame:
    """Stratified train/val/test split by label; deterministic for a seed."""

    for column in ("uniprot_id", "label"):
        if column not in frame.columns:
            raise ValueError(f"frame has no '{column}' column")
    if not 0.0 < val_fraction < 1.0 or not 0.0 < test_fraction < 1.0:
        raise ValueError("val_fraction and test_fraction must be in (0, 1)")
    if val_fraction + test_fraction >= 1.0:
        raise ValueError("val_fraction + test_fraction must be < 1")
    if frame["uniprot_id"].duplicated().any():
        raise ValueError("frame has duplicate uniprot_id values")
    labels = sorted(frame["label"].unique().tolist())
    if len(labels) < 2:
        raise ValueError("frame needs both classes")
    rng = np.random.default_rng(int(seed))
    splits = pd.Series("train", index=frame.index, dtype=object)
    for label in labels:
        positions = frame.index[frame["label"] == label].to_numpy()
        positions = frame.loc[positions].sort_values("uniprot_id").index.to_numpy()
        if len(positions) < 3:
            raise ValueError(f"class {label} needs at least 3 proteins")
        n_val, n_test = _split_sizes(len(positions), val_fraction, test_fraction)
        order = rng.permutation(len(positions))
        splits.loc[positions[order[:n_val]]] = "val"
        splits.loc[positions[order[n_val : n_val + n_test]]] = "test"
    out = frame.copy()
    out["split"] = splits.astype(str)
    return out


def predict_toxicity(model: nn.Module, matrix: np.ndarray, batch_size: int = 256) -> np.ndarray:
    """Sigmoid toxic probability for every row in ``matrix``."""

    model.eval()
    outputs = []
    with torch.no_grad():
        for start in range(0, len(matrix), batch_size):
            batch = torch.from_numpy(np.asarray(matrix[start : start + batch_size], dtype=np.float32))
            outputs.append(torch.sigmoid(model(batch)).cpu().numpy())
    if not outputs:
        return np.zeros(0, dtype=np.float32)
    scores = np.concatenate(outputs, axis=0).astype(np.float32)
    if not np.isfinite(scores).all() or (scores.size and (scores.min() < 0 or scores.max() > 1)):
        raise ValueError("toxicity model produced scores outside [0, 1]")
    return scores


def _seed_torch(seed: int) -> torch.Generator:
    np.random.seed(int(seed))
    torch.manual_seed(int(seed))
    generator = torch.Generator()
    generator.manual_seed(int(seed))
    return generator


def train_mlp(
    x_train: np.ndarray,
    y_train: np.ndarray,
    x_val: np.ndarray,
    y_val: np.ndarray,
    *,
    dim: int,
    hidden: int,
    dropout: float,
    lr: float,
    weight_decay: float = 1e-4,
    epochs: int = 100,
    patience: int = 10,
    batch_size: int = 32,
    seed: int = 0,
) -> dict:
    """Train one MLP; validation AUPR picks the best epoch and stops early."""

    if lr <= 0:
        raise ValueError(f"lr must be positive, got {lr}")
    if epochs < 1 or patience < 1 or batch_size < 1:
        raise ValueError("epochs, patience and batch_size must be positive")
    generator = _seed_torch(seed)
    train_x = torch.from_numpy(np.asarray(x_train, dtype=np.float32))
    train_y = torch.from_numpy(np.asarray(y_train, dtype=np.float32))
    val_x = torch.from_numpy(np.asarray(x_val, dtype=np.float32))
    y_val = np.asarray(y_val, dtype=int)
    if len(train_x) == 0 or len(val_x) == 0:
        raise ValueError("train and val splits must not be empty")

    positives = float(train_y.sum().item())
    negatives = float(len(train_y) - positives)
    pos_weight = min(max(negatives / max(positives, 1.0), 1.0), POS_WEIGHT_CAP)
    criterion = nn.BCEWithLogitsLoss(pos_weight=torch.tensor(pos_weight))
    model = ToxicityMLP(dim, hidden, dropout)
    optimizer = torch.optim.Adam(model.parameters(), lr=lr, weight_decay=weight_decay)

    best_aupr = -1.0
    best_epoch = 0
    best_state = copy.deepcopy(model.state_dict())
    stale = 0
    history = []
    for epoch in range(1, epochs + 1):
        model.train()
        order = torch.randperm(len(train_x), generator=generator)
        for start in range(0, len(train_x), batch_size):
            batch = order[start : start + batch_size]
            optimizer.zero_grad()
            loss = criterion(model(train_x[batch]), train_y[batch])
            loss.backward()
            optimizer.step()
        scores = predict_toxicity(model, val_x.numpy())
        metrics = binary_metrics(y_val, scores)
        aupr = metrics["aupr"]
        value = float(aupr) if np.isfinite(aupr) else -1.0
        history.append(
            {
                "epoch": epoch,
                "val_aupr": round(value, 6),
                "val_roc_auc": round(metrics["roc_auc"], 6) if np.isfinite(metrics["roc_auc"]) else None,
            }
        )
        if value > best_aupr:
            best_aupr, best_epoch, stale = value, epoch, 0
            best_state = copy.deepcopy(model.state_dict())
        else:
            stale += 1
            if stale >= patience:
                break
    model.load_state_dict(best_state)
    model.eval()
    return {
        "model": model,
        "seed": int(seed),
        "val_aupr": round(best_aupr, 6),
        "best_epoch": best_epoch,
        "epochs_run": len(history),
        "history": history,
    }


def save_checkpoint(path: Path, model: nn.Module, meta: dict) -> None:
    path = Path(path)
    ensure_dir(path.parent)
    torch.save({"state_dict": model.state_dict(), "meta": meta}, path)


def load_checkpoint(path: Path) -> tuple[ToxicityMLP, dict]:
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"missing checkpoint {path}; run 'python -m therapeutics toxicity' first")
    payload = torch.load(path, map_location="cpu", weights_only=True)
    meta = payload["meta"]
    model = ToxicityMLP(int(meta["dim"]), int(meta["hidden"]), float(meta["dropout"]))
    model.load_state_dict(payload["state_dict"])
    model.eval()
    return model, meta


def _row(model: str, seed, split: str, metrics: dict) -> dict:
    return {
        "model": model,
        "seed": "" if seed is None else int(seed),
        "split": split,
        **{key: metrics[key] for key in (
            "aupr", "roc_auc", "fmax", "f1", "precision", "recall", "accuracy", "threshold", "n"
        )},
    }


def _markdown(rows: list[dict]) -> str:
    lines = [
        "# PPD-22 — Dự đoán độc tính protein",
        "",
        "| Model | Seed | Split | AUPR | ROC-AUC | Fmax | F1 |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for row in rows:
        lines.append(
            f"| {row['model']} | {row['seed']} | {row['split']} | {row['aupr']:.4f} | "
            f"{row['roc_auc']:.4f} | {row['fmax']:.4f} | {row['f1']:.4f} |"
        )
    return "\n".join(lines) + "\n"


def run_toxicity(settings: dict, force: bool = False) -> dict:
    """Download labels, compute ESM-2 features, train 3 seeds and evaluate."""

    started = time.perf_counter()
    tox = settings.get("toxicity") or {}
    paths = settings["paths"]
    ext_dir = ensure_dir(paths["external_dir"] / "toxicity")
    model_dir = ensure_dir(paths["models_dir"] / "toxicity")
    results_dir = ensure_dir(paths["results_dir"])
    esm2_model = str(tox.get("esm2_model", "facebook/esm2_t6_8M_UR50D"))
    val_fraction = float(tox.get("val_fraction", 0.15))
    test_fraction = float(tox.get("test_fraction", 0.15))
    threshold = float(tox.get("threshold", 0.5))

    labels = fetch_toxicity_labels(settings, force=force)
    frame = split_labels(labels, val_fraction, test_fraction, seed=int(tox.get("split_seed", 0)))
    frame = frame.sort_values("uniprot_id").reset_index(drop=True)

    from experiments.ablation.features import compute_esm2_embeddings, load_embedding_table

    embeddings_path = ext_dir / "esm2" / "embeddings.parquet"
    meta_path = embeddings_path.parent / "meta.json"
    need = force or not embeddings_path.is_file() or not meta_path.is_file()
    if not need:
        try:
            cached = json.loads(meta_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            cached = {}
        need = cached.get("model_name") != esm2_model
    if not need:
        ids, matrix = load_embedding_table(embeddings_path)
        need = any(uid not in set(ids) for uid in frame["uniprot_id"])
    if need:
        compute_esm2_embeddings(
            frame[["uniprot_id", "sequence"]], embeddings_path, model_name=esm2_model
        )
        ids, matrix = load_embedding_table(embeddings_path)
    index = {uid: position for position, uid in enumerate(ids)}
    missing = [uid for uid in frame["uniprot_id"] if uid not in index]
    if missing:
        raise ValueError(f"missing embeddings for {len(missing)} proteins, e.g. {missing[:3]}")
    order = np.array([index[uid] for uid in frame["uniprot_id"]], dtype=int)
    x_all = matrix[order].astype(np.float32)
    y_all = frame["label"].to_numpy(dtype=np.int64)
    splits = frame["split"].to_numpy()
    train_mask = splits == "train"
    val_mask = splits == "val"
    test_mask = splits == "test"
    for name, mask in (("train", train_mask), ("val", val_mask), ("test", test_mask)):
        if not mask.any():
            raise ValueError(f"{name} split is empty")

    from sklearn.linear_model import LogisticRegression

    baseline = LogisticRegression(max_iter=2000, class_weight="balanced", random_state=0)
    baseline.fit(x_all[train_mask], y_all[train_mask])
    rows = []
    for split_name, mask in (("val", val_mask), ("test", test_mask)):
        scores = baseline.predict_proba(x_all[mask])[:, 1]
        rows.append(_row("logreg", None, split_name, binary_metrics(y_all[mask], scores, threshold)))

    seeds = [int(seed) for seed in (tox.get("seeds") or [0, 1, 2])]
    runs = []
    for seed in seeds:
        run = train_mlp(
            x_all[train_mask],
            y_all[train_mask],
            x_all[val_mask],
            y_all[val_mask],
            dim=int(x_all.shape[1]),
            hidden=int(tox.get("hidden", 256)),
            dropout=float(tox.get("dropout", 0.3)),
            lr=float(tox.get("lr", 1e-3)),
            weight_decay=float(tox.get("weight_decay", 1e-4)),
            epochs=int(tox.get("epochs", 100)),
            patience=int(tox.get("patience", 10)),
            batch_size=int(tox.get("batch_size", 32)),
            seed=seed,
        )
        metrics_by_split = {}
        for split_name, mask in (("val", val_mask), ("test", test_mask)):
            scores = predict_toxicity(run["model"], x_all[mask])
            metrics = binary_metrics(y_all[mask], scores, threshold)
            metrics_by_split[split_name] = metrics
            rows.append(_row("mlp", seed, split_name, metrics))
        runs.append(
            {
                "seed": seed,
                "val_aupr": metrics_by_split["val"]["aupr"],
                "test_aupr": metrics_by_split["test"]["aupr"],
                "best_epoch": run["best_epoch"],
                "epochs_run": run["epochs_run"],
            }
        )
    best = max(runs, key=lambda item: (item["val_aupr"] if np.isfinite(item["val_aupr"]) else -1.0))
    best_run = train_mlp(
        x_all[train_mask],
        y_all[train_mask],
        x_all[val_mask],
        y_all[val_mask],
        dim=int(x_all.shape[1]),
        hidden=int(tox.get("hidden", 256)),
        dropout=float(tox.get("dropout", 0.3)),
        lr=float(tox.get("lr", 1e-3)),
        weight_decay=float(tox.get("weight_decay", 1e-4)),
        epochs=int(tox.get("epochs", 100)),
        patience=int(tox.get("patience", 10)),
        batch_size=int(tox.get("batch_size", 32)),
        seed=int(best["seed"]),
    )
    meta = {
        "model_version": MODEL_VERSION,
        "dim": int(x_all.shape[1]),
        "hidden": int(tox.get("hidden", 256)),
        "dropout": float(tox.get("dropout", 0.3)),
        "esm2_model": esm2_model,
        "threshold": threshold,
        "seed": int(best["seed"]),
        "val_aupr": best["val_aupr"],
        "label_source": "UniProt reviewed keyword KW-0800 (Toxin) vs reviewed non-toxin",
    }
    save_checkpoint(model_dir / "checkpoint.pt", best_run["model"], meta)

    frame_out = pd.DataFrame(rows)
    frame_out.to_csv(results_dir / "toxicity_metrics.csv", index=False)
    (results_dir / "toxicity.md").write_text(_markdown(rows), encoding="utf-8")
    summary = {
        "model_version": MODEL_VERSION,
        "n_positive": int((frame["label"] == 1).sum()),
        "n_negative": int((frame["label"] == 0).sum()),
        "n_train": int(train_mask.sum()),
        "n_val": int(val_mask.sum()),
        "n_test": int(test_mask.sum()),
        "dim": int(x_all.shape[1]),
        "best_seed": int(best["seed"]),
        "seeds": runs,
        "rows": rows,
        "duration_seconds": round(time.perf_counter() - started, 2),
    }
    write_json(model_dir / "metrics.json", summary)
    return summary

"""Drug-target interaction (DTI) affinity prediction on the Davis dataset (PPD-22)."""

from __future__ import annotations

import copy
import json
import pickle
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch import nn

from .common import ensure_dir, download_file, write_json
from .metrics import binary_metrics, regression_metrics

DAVIS_FILES = ("Y", "ligands_can.txt", "proteins.txt")
MODEL_VERSION = "dti-mlp-0.1"
PAIR_COLUMNS = ["drug_id", "target_id", "smiles", "sequence", "pkd", "label"]


class DTINet(nn.Module):
    """Two input branches (protein embedding, drug fingerprint) with a regression head."""

    def __init__(self, protein_dim: int, drug_dim: int, hidden: int, dropout: float):
        super().__init__()
        if protein_dim < 1 or drug_dim < 1 or hidden < 1:
            raise ValueError("protein_dim, drug_dim and hidden must be positive")
        if not 0.0 <= dropout < 1.0:
            raise ValueError(f"dropout must be in [0, 1), got {dropout}")
        self.protein = nn.Sequential(nn.Linear(protein_dim, hidden), nn.ReLU(), nn.Dropout(dropout))
        self.drug = nn.Sequential(nn.Linear(drug_dim, hidden), nn.ReLU(), nn.Dropout(dropout))
        self.head = nn.Sequential(
            nn.Linear(2 * hidden, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, 1),
        )

    def forward(self, protein: torch.Tensor, drug: torch.Tensor) -> torch.Tensor:
        merged = torch.cat([self.protein(protein), self.drug(drug)], dim=1)
        return self.head(merged).squeeze(-1)


def load_davis_raw(directory: Path) -> dict:
    """Read GraphDTA Davis files: ligand SMILES, protein sequences and Kd matrix."""

    directory = Path(directory)
    for name in DAVIS_FILES:
        path = directory / name
        if not path.is_file():
            raise FileNotFoundError(f"missing Davis file {path}")
    with (directory / "ligands_can.txt").open("r", encoding="utf-8") as handle:
        ligands = json.load(handle)
    with (directory / "proteins.txt").open("r", encoding="utf-8") as handle:
        proteins = json.load(handle)
    with (directory / "Y").open("rb") as handle:
        raw = pickle.load(handle, encoding="latin1")
    matrix = np.asarray(raw, dtype=np.float64)
    if matrix.ndim != 2:
        raise ValueError(f"Davis Y must be 2D, got shape {matrix.shape}")
    if matrix.shape != (len(ligands), len(proteins)):
        raise ValueError(
            f"Davis Y shape {matrix.shape} does not match ligands {len(ligands)} x proteins {len(proteins)}"
        )
    return {"ligands": ligands, "proteins": proteins, "affinity_nm": matrix}


def kd_to_pkd(values: np.ndarray) -> np.ndarray:
    """Kd in nM to pKd = -log10(Kd in M) = 9 - log10(Kd in nM)."""

    array = np.asarray(values, dtype=np.float64)
    if not np.isfinite(array).all():
        raise ValueError("Kd values must be finite")
    if (array <= 0).any():
        raise ValueError("Kd values must be positive")
    return 9.0 - np.log10(array)


def build_dti_pairs(
    directory: Path, active_threshold: float = 7.0, max_targets: int | None = None
) -> pd.DataFrame:
    """Long table of (drug, target, SMILES, sequence, pKd, label) pairs."""

    raw = load_davis_raw(directory)
    ligand_items = [(str(cid), str(smiles).strip()) for cid, smiles in raw["ligands"].items()]
    target_items = [(str(name), str(seq).strip().upper()) for name, seq in raw["proteins"].items()]
    pkd = kd_to_pkd(raw["affinity_nm"])
    if max_targets is not None:
        max_targets = int(max_targets)
        if max_targets < 1:
            raise ValueError("max_targets must be positive")
        if max_targets < len(target_items):
            actives = (pkd >= float(active_threshold)).sum(axis=0)
            selected = sorted(
                range(len(target_items)),
                key=lambda column: (-int(actives[column]), target_items[column][0]),
            )[:max_targets]
            selected = sorted(selected)
            pkd = pkd[:, selected]
            target_items = [target_items[column] for column in selected]
    rows = []
    for drug_index, (cid, smiles) in enumerate(ligand_items):
        if not smiles:
            raise ValueError(f"drug {cid} has an empty SMILES")
    for target_index, (target, sequence) in enumerate(target_items):
        if not sequence:
            raise ValueError(f"target {target} has an empty sequence")
        for drug_index, (cid, smiles) in enumerate(ligand_items):
            value = float(pkd[drug_index, target_index])
            rows.append(
                {
                    "drug_id": cid,
                    "target_id": target,
                    "smiles": smiles,
                    "sequence": sequence,
                    "pkd": round(value, 4),
                    "label": int(value >= float(active_threshold)),
                }
            )
    frame = pd.DataFrame(rows, columns=PAIR_COLUMNS)
    if frame.duplicated(["drug_id", "target_id"]).any():
        raise ValueError("Davis pairs contain duplicates")
    if frame["label"].nunique() < 2:
        raise ValueError(f"no active/inactive pair at threshold {active_threshold}; lower it or add targets")
    return frame


def morgan_fingerprint(smiles: str, radius: int = 2, bits: int = 1024) -> np.ndarray:
    """Morgan fingerprint (binary) of a SMILES string."""

    from rdkit import Chem
    from rdkit.Chem import rdFingerprintGenerator

    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("SMILES must be a non-empty string")
    if int(radius) < 1:
        raise ValueError(f"radius must be positive, got {radius}")
    if int(bits) < 1:
        raise ValueError(f"bits must be positive, got {bits}")
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"invalid SMILES: {smiles!r}")
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=int(radius), fpSize=int(bits))
    fingerprint = generator.GetFingerprint(molecule)
    vector = np.zeros(int(bits), dtype=np.float32)
    for index in fingerprint.GetOnBits():
        if 0 <= index < int(bits):
            vector[index] = 1.0
    return vector


def fingerprint_matrix(smiles: list[str], radius: int = 2, bits: int = 1024) -> np.ndarray:
    if not smiles:
        raise ValueError("no SMILES to featurize")
    return np.stack([morgan_fingerprint(item, radius, bits) for item in smiles]).astype(np.float32)


def _split_sizes(total: int, val_fraction: float, test_fraction: float) -> tuple[int, int]:
    n_val = max(1, int(round(total * val_fraction)))
    n_test = max(1, int(round(total * test_fraction)))
    while n_val + n_test >= total:
        if n_test > 1:
            n_test -= 1
        elif n_val > 1:
            n_val -= 1
        else:
            raise ValueError("not enough groups for train/val/test")
    return n_val, n_test


def split_dti(
    frame: pd.DataFrame,
    val_fraction: float,
    test_fraction: float,
    seed: int = 0,
    mode: str = "target",
) -> pd.DataFrame:
    """Cold-target split (all pairs of a target stay in one split) or random pair split."""

    for column in ("drug_id", "target_id"):
        if column not in frame.columns:
            raise ValueError(f"frame has no '{column}' column")
    if not 0.0 < val_fraction < 1.0 or not 0.0 < test_fraction < 1.0:
        raise ValueError("val_fraction and test_fraction must be in (0, 1)")
    if val_fraction + test_fraction >= 1.0:
        raise ValueError("val_fraction + test_fraction must be < 1")
    if mode not in ("target", "pair"):
        raise ValueError(f"mode must be 'target' or 'pair', got {mode!r}")
    rng = np.random.default_rng(int(seed))
    split = np.full(len(frame), "train", dtype=object)
    if mode == "target":
        targets = sorted(frame["target_id"].astype(str).unique())
        if len(targets) < 3:
            raise ValueError("cold-target split needs at least 3 targets")
        n_val, n_test = _split_sizes(len(targets), val_fraction, test_fraction)
        order = rng.permutation(len(targets))
        val_targets = {targets[index] for index in order[:n_val]}
        test_targets = {targets[index] for index in order[n_val : n_val + n_test]}
        values = frame["target_id"].astype(str).to_numpy()
        split = np.where(
            np.isin(values, list(test_targets)),
            "test",
            np.where(np.isin(values, list(val_targets)), "val", "train"),
        )
    else:
        if len(frame) < 3:
            raise ValueError("random pair split needs at least 3 pairs")
        n_val, n_test = _split_sizes(len(frame), val_fraction, test_fraction)
        order = rng.permutation(len(frame))
        split[order[:n_val]] = "val"
        split[order[n_val : n_val + n_test]] = "test"
    out = frame.copy()
    out["split"] = split.astype(str)
    return out


def predict_pkd(
    model: nn.Module, protein_matrix: np.ndarray, drug_matrix: np.ndarray, batch_size: int = 512
) -> np.ndarray:
    model.eval()
    if len(protein_matrix) != len(drug_matrix):
        raise ValueError("protein and drug rows must have the same length")
    outputs = []
    with torch.no_grad():
        for start in range(0, len(protein_matrix), batch_size):
            protein = torch.from_numpy(np.asarray(protein_matrix[start : start + batch_size], dtype=np.float32))
            drug = torch.from_numpy(np.asarray(drug_matrix[start : start + batch_size], dtype=np.float32))
            outputs.append(model(protein, drug).cpu().numpy())
    if not outputs:
        return np.zeros(0, dtype=np.float32)
    values = np.concatenate(outputs, axis=0).astype(np.float32)
    if not np.isfinite(values).all():
        raise ValueError("DTI model produced non-finite values")
    return values


def train_dti_one(
    protein_train: np.ndarray,
    drug_train: np.ndarray,
    y_train: np.ndarray,
    protein_val: np.ndarray,
    drug_val: np.ndarray,
    y_val: np.ndarray,
    *,
    protein_dim: int,
    drug_dim: int,
    hidden: int,
    dropout: float,
    lr: float,
    weight_decay: float = 1e-4,
    epochs: int = 120,
    patience: int = 15,
    batch_size: int = 128,
    seed: int = 0,
) -> dict:
    """Train one DTI model; validation RMSE picks the best epoch and stops early."""

    if lr <= 0:
        raise ValueError(f"lr must be positive, got {lr}")
    if epochs < 1 or patience < 1 or batch_size < 1:
        raise ValueError("epochs, patience and batch_size must be positive")
    np.random.seed(int(seed))
    torch.manual_seed(int(seed))
    generator = torch.Generator()
    generator.manual_seed(int(seed))

    p_train = torch.from_numpy(np.asarray(protein_train, dtype=np.float32))
    d_train = torch.from_numpy(np.asarray(drug_train, dtype=np.float32))
    t_train = torch.from_numpy(np.asarray(y_train, dtype=np.float32))
    p_val = np.asarray(protein_val, dtype=np.float32)
    d_val = np.asarray(drug_val, dtype=np.float32)
    true_val = np.asarray(y_val, dtype=np.float32)
    if len(p_train) == 0 or len(p_val) == 0:
        raise ValueError("train and val splits must not be empty")

    model = DTINet(protein_dim, drug_dim, hidden, dropout)
    criterion = nn.MSELoss()
    optimizer = torch.optim.Adam(model.parameters(), lr=lr, weight_decay=weight_decay)
    best_rmse = float("inf")
    best_epoch = 0
    best_state = copy.deepcopy(model.state_dict())
    stale = 0
    history = []
    for epoch in range(1, epochs + 1):
        model.train()
        order = torch.randperm(len(p_train), generator=generator)
        for start in range(0, len(p_train), batch_size):
            batch = order[start : start + batch_size]
            optimizer.zero_grad()
            loss = criterion(model(p_train[batch], d_train[batch]), t_train[batch])
            loss.backward()
            optimizer.step()
        predicted = predict_pkd(model, p_val, d_val)
        rmse = regression_metrics(true_val, predicted)["rmse"]
        history.append({"epoch": epoch, "val_rmse": round(float(rmse), 6)})
        if rmse < best_rmse:
            best_rmse, best_epoch, stale = rmse, epoch, 0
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
        "val_rmse": round(float(best_rmse), 6),
        "best_epoch": best_epoch,
        "epochs_run": len(history),
        "history": history,
    }


def save_checkpoint(path: Path, model: nn.Module, meta: dict) -> None:
    path = Path(path)
    ensure_dir(path.parent)
    torch.save({"state_dict": model.state_dict(), "meta": meta}, path)


def load_checkpoint(path: Path) -> tuple[DTINet, dict]:
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"missing checkpoint {path}; run 'python -m therapeutics dti' first")
    payload = torch.load(path, map_location="cpu", weights_only=True)
    meta = payload["meta"]
    model = DTINet(
        int(meta["protein_dim"]), int(meta["drug_dim"]), int(meta["hidden"]), float(meta["dropout"])
    )
    model.load_state_dict(payload["state_dict"])
    model.eval()
    return model, meta


def _row(model: str, seed, split: str, regression: dict, classification: dict) -> dict:
    return {
        "model": model,
        "seed": "" if seed is None else int(seed),
        "split": split,
        "aupr": classification["aupr"],
        "roc_auc": classification["roc_auc"],
        "fmax": classification["fmax"],
        "f1": classification["f1"],
        "precision": classification["precision"],
        "recall": classification["recall"],
        "accuracy": classification["accuracy"],
        "threshold": classification["threshold"],
        "n": classification["n"],
        "rmse": regression["rmse"],
        "mae": regression["mae"],
        "pearson": regression["pearson"],
    }


def _markdown(rows: list[dict]) -> str:
    lines = [
        "# PPD-22 — Dự đoán tương tác thuốc-protein (Davis)",
        "",
        "| Model | Seed | Split | AUPR | ROC-AUC | F1 | RMSE | Pearson | n |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for row in rows:
        pearson = "nan" if not np.isfinite(row["pearson"]) else f"{row['pearson']:.4f}"
        lines.append(
            f"| {row['model']} | {row['seed']} | {row['split']} | {row['aupr']:.4f} | "
            f"{row['roc_auc']:.4f} | {row['f1']:.4f} | {row['rmse']:.4f} | {pearson} | {row['n']} |"
        )
    return "\n".join(lines) + "\n"


def run_dti(settings: dict, force: bool = False) -> dict:
    """Download Davis, compute ESM-2 + Morgan features, train 3 seeds and evaluate."""

    started = time.perf_counter()
    dti = settings.get("dti") or {}
    paths = settings["paths"]
    ext_dir = ensure_dir(paths["external_dir"] / "dti")
    raw_dir = ensure_dir(ext_dir / "raw")
    model_dir = ensure_dir(paths["models_dir"] / "dti")
    results_dir = ensure_dir(paths["results_dir"])
    base_url = str(dti["dataset_url"]).rstrip("/")
    for name in DAVIS_FILES:
        download_file(f"{base_url}/{name}", raw_dir / name, timeout=120, force=force)

    active_threshold = float(dti.get("active_threshold", 7.0))
    pairs_path = ext_dir / "davis_pairs.parquet"
    if force or not pairs_path.is_file():
        frame = build_dti_pairs(raw_dir, active_threshold, dti.get("max_targets"))
        frame.to_parquet(pairs_path, index=False)
    else:
        frame = pd.read_parquet(pairs_path)
        if list(frame.columns) != PAIR_COLUMNS:
            raise ValueError(f"stored pairs {pairs_path} have an unexpected format")
    frame = split_dti(
        frame,
        float(dti.get("val_fraction", 0.15)),
        float(dti.get("test_fraction", 0.15)),
        seed=int(dti.get("split_seed", 0)),
        mode=str(dti.get("split_mode", "target")),
    ).reset_index(drop=True)

    esm2_model = str(dti.get("esm2_model", "facebook/esm2_t6_8M_UR50D"))
    from experiments.ablation.features import compute_esm2_embeddings, load_embedding_table

    targets = (
        frame[["target_id", "sequence"]]
        .drop_duplicates("target_id")
        .rename(columns={"target_id": "uniprot_id"})
        .sort_values("uniprot_id")
        .reset_index(drop=True)
    )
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
        ids, protein_matrix = load_embedding_table(embeddings_path)
        need = any(target not in set(ids) for target in targets["uniprot_id"])
    if need:
        compute_esm2_embeddings(
            targets[["uniprot_id", "sequence"]], embeddings_path, model_name=esm2_model
        )
        ids, protein_matrix = load_embedding_table(embeddings_path)
    protein_index = {target: position for position, target in enumerate(ids)}
    missing = [target for target in targets["uniprot_id"] if target not in protein_index]
    if missing:
        raise ValueError(f"missing ESM-2 embeddings for {len(missing)} targets, e.g. {missing[:3]}")

    radius = int(dti.get("fp_radius", 2))
    bits = int(dti.get("fp_bits", 1024))
    drugs = frame[["drug_id", "smiles"]].drop_duplicates("drug_id").sort_values("drug_id")
    drug_ids = drugs["drug_id"].astype(str).tolist()
    drug_matrix = fingerprint_matrix(drugs["smiles"].astype(str).tolist(), radius, bits)
    drug_index = {drug: position for position, drug in enumerate(drug_ids)}

    row_protein = np.array([protein_index[str(value)] for value in frame["target_id"]], dtype=int)
    row_drug = np.array([drug_index[str(value)] for value in frame["drug_id"]], dtype=int)
    protein_rows = protein_matrix[row_protein].astype(np.float32)
    drug_rows = drug_matrix[row_drug].astype(np.float32)
    y_all = frame["pkd"].to_numpy(dtype=np.float32)
    labels = frame["label"].to_numpy(dtype=int)
    splits = frame["split"].to_numpy()
    train_mask = splits == "train"
    val_mask = splits == "val"
    test_mask = splits == "test"
    for name, mask in (("train", train_mask), ("val", val_mask), ("test", test_mask)):
        if not mask.any():
            raise ValueError(f"{name} split is empty")

    rows = []
    baseline_value = float(y_all[train_mask].mean())
    for split_name, mask in (("val", val_mask), ("test", test_mask)):
        predicted = np.full(int(mask.sum()), baseline_value, dtype=np.float32)
        rows.append(
            _row(
                "train_mean",
                None,
                split_name,
                regression_metrics(y_all[mask], predicted),
                binary_metrics(labels[mask], predicted, active_threshold),
            )
        )

    seeds = [int(seed) for seed in (dti.get("seeds") or [0, 1, 2])]
    runs = []
    for seed in seeds:
        run = train_dti_one(
            protein_rows[train_mask],
            drug_rows[train_mask],
            y_all[train_mask],
            protein_rows[val_mask],
            drug_rows[val_mask],
            y_all[val_mask],
            protein_dim=int(protein_matrix.shape[1]),
            drug_dim=int(drug_matrix.shape[1]),
            hidden=int(dti.get("hidden", 256)),
            dropout=float(dti.get("dropout", 0.3)),
            lr=float(dti.get("lr", 1e-3)),
            weight_decay=float(dti.get("weight_decay", 1e-4)),
            epochs=int(dti.get("epochs", 120)),
            patience=int(dti.get("patience", 15)),
            batch_size=int(dti.get("batch_size", 128)),
            seed=seed,
        )
        metrics_by_split = {}
        for split_name, mask in (("val", val_mask), ("test", test_mask)):
            predicted = predict_pkd(run["model"], protein_rows[mask], drug_rows[mask])
            regression = regression_metrics(y_all[mask], predicted)
            classification = binary_metrics(labels[mask], predicted, active_threshold)
            metrics_by_split[split_name] = (regression, classification)
            rows.append(_row("dti_mlp", seed, split_name, regression, classification))
        runs.append(
            {
                "seed": seed,
                "val_rmse": metrics_by_split["val"][0]["rmse"],
                "val_aupr": metrics_by_split["val"][1]["aupr"],
                "test_rmse": metrics_by_split["test"][0]["rmse"],
                "test_aupr": metrics_by_split["test"][1]["aupr"],
                "best_epoch": run["best_epoch"],
                "epochs_run": run["epochs_run"],
            }
        )
    best = min(runs, key=lambda item: item["val_rmse"])
    best_run = train_dti_one(
        protein_rows[train_mask],
        drug_rows[train_mask],
        y_all[train_mask],
        protein_rows[val_mask],
        drug_rows[val_mask],
        y_all[val_mask],
        protein_dim=int(protein_matrix.shape[1]),
        drug_dim=int(drug_matrix.shape[1]),
        hidden=int(dti.get("hidden", 256)),
        dropout=float(dti.get("dropout", 0.3)),
        lr=float(dti.get("lr", 1e-3)),
        weight_decay=float(dti.get("weight_decay", 1e-4)),
        epochs=int(dti.get("epochs", 120)),
        patience=int(dti.get("patience", 15)),
        batch_size=int(dti.get("batch_size", 128)),
        seed=int(best["seed"]),
    )
    meta = {
        "model_version": MODEL_VERSION,
        "protein_dim": int(protein_matrix.shape[1]),
        "drug_dim": int(drug_matrix.shape[1]),
        "hidden": int(dti.get("hidden", 256)),
        "dropout": float(dti.get("dropout", 0.3)),
        "fp_radius": radius,
        "fp_bits": bits,
        "esm2_model": esm2_model,
        "threshold": active_threshold,
        "seed": int(best["seed"]),
        "val_rmse": float(best["val_rmse"]),
        "dataset": "Davis (GraphDTA files, Kd in nM -> pKd)",
    }
    save_checkpoint(model_dir / "checkpoint.pt", best_run["model"], meta)
    frame_out = pd.DataFrame(rows)
    frame_out.to_csv(results_dir / "dti_metrics.csv", index=False)
    (results_dir / "dti.md").write_text(_markdown(rows), encoding="utf-8")
    summary = {
        "model_version": MODEL_VERSION,
        "dataset": "davis",
        "n_pairs": int(len(frame)),
        "n_drugs": len(drug_ids),
        "n_targets": len(targets),
        "n_train": int(train_mask.sum()),
        "n_val": int(val_mask.sum()),
        "n_test": int(test_mask.sum()),
        "split_mode": str(dti.get("split_mode", "target")),
        "active_threshold": active_threshold,
        "protein_dim": int(protein_matrix.shape[1]),
        "drug_dim": int(drug_matrix.shape[1]),
        "baseline_train_mean_pkd": round(baseline_value, 4),
        "best_seed": int(best["seed"]),
        "seeds": runs,
        "rows": rows,
        "duration_seconds": round(time.perf_counter() - started, 2),
    }
    write_json(model_dir / "metrics.json", summary)
    return summary

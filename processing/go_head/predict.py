"""Score every protein with the trained GO head and write the predictions."""

from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import pandas as pd

from .dataset import load_embeddings, load_splits
from .model import load_checkpoint, predict_scores

PREDICTION_COLUMNS = ["uniprot_id", "go_id", "score", "namespace", "split", "model_version"]


def predict_namespace(
    models_dir: Path,
    embeddings_path: Path,
    splits_path: Path,
    namespace: str,
    output_dir: Path,
    top_k: int = 5,
) -> dict:
    namespace = namespace.upper()
    model_path = Path(models_dir) / namespace / "checkpoint.pt"
    if not model_path.is_file():
        raise FileNotFoundError(f"missing checkpoint {model_path}; run 'go_head train' first")
    model, meta = load_checkpoint(model_path)
    terms = list(meta["terms"])
    ids, X = load_embeddings(embeddings_path, namespace)
    if X.shape[1] != int(meta["dim"]):
        raise ValueError(
            f"{namespace}: embedding has {X.shape[1]} dims, but the checkpoint expects {meta['dim']}"
        )
    splits = load_splits(splits_path)
    missing = [uniprot_id for uniprot_id in ids if uniprot_id not in splits]
    if missing:
        raise ValueError(f"proteins missing from splits: {', '.join(missing[:5])}")
    scores = predict_scores(model, X)
    if len(terms) and (not np.isfinite(scores).all() or scores.min() < 0.0 or scores.max() > 1.0):
        raise ValueError(f"{namespace}: score outside [0, 1] or not finite")
    model_version = meta.get("model_version", "unknown")

    frame = pd.DataFrame(
        {
            "uniprot_id": [uniprot_id for uniprot_id in ids for _ in terms],
            "go_id": terms * len(ids),
            "score": scores.reshape(-1).astype(float),
        }
    )
    frame["namespace"] = namespace
    frame["split"] = frame["uniprot_id"].map(splits)
    frame["model_version"] = model_version
    expected = len(ids) * len(terms)
    if len(frame) != expected:
        raise ValueError(f"{namespace}: {len(frame)} rows, expected {expected}")
    frame = frame[PREDICTION_COLUMNS]

    target = Path(output_dir) / namespace
    target.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(target / "predictions.parquet", index=False)

    preview = []
    for uniprot_id in ids:
        subset = frame[frame["uniprot_id"] == uniprot_id].sort_values("score", ascending=False)
        preview.append(
            {
                "uniprot_id": uniprot_id,
                "split": splits[uniprot_id],
                "top_go_ids": ",".join(subset["go_id"].head(top_k)),
                "top_scores": ",".join(f"{value:.4f}" for value in subset["score"].head(top_k)),
            }
        )
    pd.DataFrame(preview).to_csv(target / "top_terms.csv", index=False)
    return {
        "namespace": namespace,
        "proteins": len(ids),
        "terms": len(terms),
        "rows": len(frame),
        "min_score": round(float(frame["score"].min()), 6) if len(frame) else 0.0,
        "max_score": round(float(frame["score"].max()), 6) if len(frame) else 0.0,
        "model_version": model_version,
    }


def run_predict(
    models_dir: Path,
    embeddings_path: Path,
    splits_path: Path,
    output_dir: Path,
    namespaces: tuple[str, ...] = ("MF", "BP", "CC"),
    top_k: int = 5,
) -> dict:
    started = time.perf_counter()
    results = {
        namespace: predict_namespace(
            models_dir, embeddings_path, splits_path, namespace, output_dir, top_k=top_k
        )
        for namespace in namespaces
    }
    return {
        "namespaces": results,
        "duration_seconds": round(time.perf_counter() - started, 2),
    }

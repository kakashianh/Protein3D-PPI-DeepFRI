"""Write GNN predictions per namespace in the PPD-18 evaluation format."""

from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import pandas as pd

from .data import export_dir, load_export
from .model import load_checkpoint, model_version, predict_scores

PREDICTION_COLUMNS = ["uniprot_id", "go_id", "score", "namespace", "split", "model_version"]


def predict_namespace(
    model_name: str,
    namespace: str,
    graph_root: Path,
    prefix: str,
    models_dir: Path,
    predictions_dir: Path,
) -> dict:
    namespace = namespace.upper()
    model_name = model_name.lower()
    model_dir = Path(models_dir) / model_name / namespace
    model, meta = load_checkpoint(model_dir / "checkpoint.pt")
    if str(meta.get("namespace", "")).upper() != namespace:
        raise ValueError(f"checkpoint namespace {meta.get('namespace')!r} does not match {namespace!r}")

    data, export_meta, node_index = load_export(export_dir(graph_root, prefix, namespace))
    if str(export_meta.get("namespace", "")).upper() != namespace:
        raise ValueError(
            f"export namespace {export_meta.get('namespace')!r} does not match {namespace!r}"
        )
    if int(export_meta.get("embedding_dim", -1)) != int(meta["dim"]) or data.x.shape[1] != int(meta["dim"]):
        raise ValueError(
            f"{namespace}: graph features have {data.x.shape[1]} dims, checkpoint expects {meta['dim']}"
        )
    terms = [str(term) for term in meta["terms"]]
    if len(terms) != len(set(terms)):
        raise ValueError(f"{namespace}: checkpoint has duplicate GO terms")
    scores = predict_scores(model, data.x, data.edge_index)
    if scores.shape != (data.num_nodes, len(terms)):
        raise ValueError(f"{namespace}: score shape {scores.shape} does not match model terms")

    uniprot_ids = [str(value) for value in node_index["uniprot_id"]]
    splits = [str(value) for value in node_index["split"]]
    frame = pd.DataFrame(
        {
            "uniprot_id": [uniprot_id for uniprot_id in uniprot_ids for _ in terms],
            "go_id": terms * len(uniprot_ids),
            "score": scores.reshape(-1).astype(float),
            "namespace": namespace,
            "split": [split for split in splits for _ in terms],
            "model_version": meta.get("model_version", model_version(model_name)),
        }
    )
    expected = len(uniprot_ids) * len(terms)
    if len(frame) != expected or frame.duplicated(["uniprot_id", "go_id"]).any():
        raise ValueError(f"{namespace}: predictions have {len(frame)} rows, expected {expected}")
    if not np.isfinite(frame["score"]).all():
        raise ValueError(f"{namespace}: predictions contain non-finite scores")
    frame = frame[PREDICTION_COLUMNS]

    target_dir = Path(predictions_dir) / model_name / namespace
    target_dir.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(target_dir / "predictions.parquet", index=False)
    return {
        "model": model_name,
        "namespace": namespace,
        "proteins": len(uniprot_ids),
        "terms": len(terms),
        "rows": len(frame),
        "min_score": round(float(frame["score"].min()), 6) if len(frame) else 0.0,
        "max_score": round(float(frame["score"].max()), 6) if len(frame) else 0.0,
        "model_version": str(frame["model_version"].iloc[0]) if len(frame) else "",
    }


def run_predict(
    graph_root: Path,
    prefix: str,
    models_dir: Path,
    predictions_dir: Path,
    namespaces: tuple[str, ...] = ("MF", "BP", "CC"),
    models: tuple[str, ...] = ("graphsage", "gat"),
) -> dict:
    started = time.perf_counter()
    results = {}
    for namespace in namespaces:
        for model_name in models:
            key = f"{model_name.lower()}/{namespace.upper()}"
            results[key] = predict_namespace(
                model_name, namespace, graph_root, prefix, models_dir, predictions_dir
            )
    return {
        "runs": results,
        "duration_seconds": round(time.perf_counter() - started, 2),
    }

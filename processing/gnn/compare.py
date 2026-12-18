"""Compare GNN predictions with the PPD-13 GO head using the PPD-18 metrics."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from evaluation.evaluate import evaluate, load_labels, load_predictions

from .data import export_dir

CSV_COLUMNS = [
    "model",
    "namespace",
    "split",
    "fmax",
    "aupr",
    "smin",
    "n_proteins",
    "n_terms",
    "n_proteins_no_label",
]


def compare_models(
    graph_root: Path,
    prefix: str,
    baseline_predictions: Path,
    predictions_dir: Path,
    labels_path: Path,
    models: tuple[str, ...] = ("graphsage", "gat"),
    namespaces: tuple[str, ...] = ("MF", "BP", "CC"),
    splits: tuple[str, ...] = ("test", "val"),
    out_csv: Path | None = None,
    out_md: Path | None = None,
) -> list[dict]:
    """Evaluate baseline and GNN predictions on the proteins in the exported graph."""
    rows = []
    for namespace in namespaces:
        namespace = namespace.upper()
        directory = export_dir(graph_root, prefix, namespace)
        node_index = pd.read_parquet(directory / "node_index.parquet")
        split_map = node_index.loc[
            node_index["split"].astype(str) != "", ["uniprot_id", "split"]
        ]
        label_frame = load_labels(labels_path, namespace)

        sources = {"go_head": Path(baseline_predictions) / namespace / "predictions.parquet"}
        for model_name in models:
            sources[model_name] = (
                Path(predictions_dir) / model_name.lower() / namespace / "predictions.parquet"
            )
        for source_name, path in sources.items():
            if not path.is_file():
                raise FileNotFoundError(f"missing {source_name} predictions {path}")
            predictions = load_predictions(path)
            for split in splits:
                result = evaluate(
                    predictions,
                    label_frame,
                    namespace,
                    split=split,
                    splits=split_map,
                    aupr_mode="micro",
                )
                rows.append(
                    {
                        "model": result["model"],
                        "namespace": namespace,
                        "split": split,
                        "fmax": result["fmax"],
                        "aupr": result["aupr"],
                        "smin": result["smin"],
                        "n_proteins": result["n_proteins"],
                        "n_terms": result["n_terms"],
                        "n_proteins_no_label": result["n_proteins_no_label"],
                    }
                )

    frame = pd.DataFrame(rows)[CSV_COLUMNS]
    if out_csv is not None:
        out_csv = Path(out_csv)
        out_csv.parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(out_csv, index=False)
    if out_md is not None:
        columns = ["model", "namespace", "split", "fmax", "aupr", "smin", "n_proteins", "n_terms"]
        lines = [
            "| " + " | ".join(columns) + " |",
            "| " + " | ".join("---" for _ in columns) + " |",
        ]
        for row in frame[columns].itertuples(index=False):
            values = [
                f"{value:.4f}" if isinstance(value, float) else str(value)
                for value in row
            ]
            lines.append("| " + " | ".join(values) + " |")
        out_md = Path(out_md)
        out_md.parent.mkdir(parents=True, exist_ok=True)
        out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return rows

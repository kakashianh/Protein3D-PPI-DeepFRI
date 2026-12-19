"""Evaluate the 4 ablation configurations with the PPD-18 module and write reports."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from evaluation import evaluate, load_predictions

from .data import (
    NAMESPACES,
    common_proteins,
    common_split_map,
    load_positive_labels,
    load_split_map,
    pad_predictions,
    predictions_path,
    validate_alignment,
)

PER_SEED_COLUMNS = [
    "config",
    "name",
    "namespace",
    "split",
    "seed",
    "model_version",
    "fmax",
    "aupr",
    "smin",
    "n_proteins",
    "n_terms",
]
SUMMARY_COLUMNS = [
    "config",
    "name",
    "namespace",
    "split",
    "fmax_mean",
    "fmax_std",
    "aupr_mean",
    "aupr_std",
    "smin_mean",
    "smin_std",
    "n_seeds",
    "n_proteins",
    "n_terms",
]


def _mean_std(values: list[float]) -> tuple[float, float]:
    clean = [float(value) for value in values if np.isfinite(value)]
    if not clean:
        return float("nan"), float("nan")
    return float(np.mean(clean)), float(np.std(clean))


def evaluate_predictions(
    configs: list[dict],
    predictions_dir: Path,
    labels_path: Path,
    splits_path: Path,
    namespaces: tuple[str, ...] = NAMESPACES,
    seeds: tuple[int, ...] = (0, 1, 2),
    aupr_mode: str = "micro",
) -> pd.DataFrame:
    """Per-seed metrics on the proteins and GO terms shared by all configurations."""

    if not configs:
        raise ValueError("configs must not be empty")
    if not seeds:
        raise ValueError("seeds must not be empty")
    split_by_id = load_split_map(splits_path)
    rows = []
    for namespace in namespaces:
        namespace = namespace.upper()
        label_frame = load_positive_labels(labels_path, namespace)
        first_frames = {
            config["id"]: load_predictions(
                predictions_path(predictions_dir, config["id"], namespace, seeds[0])
            )
            for config in configs
        }
        proteins = common_proteins(
            split_by_id,
            [set(frame["uniprot_id"].astype(str)) for frame in first_frames.values()],
        )
        split_map = common_split_map(split_by_id, proteins)
        protein_set = set(split_map)
        label_terms = set(
            label_frame.loc[label_frame["uniprot_id"].astype(str).isin(protein_set), "go_id"].astype(str)
        )
        model_terms = {
            str(term) for frame in first_frames.values() for term in frame["go_id"].unique()
        }
        fixed_terms = sorted(label_terms | model_terms)
        padded_first = {
            config_id: pad_predictions(
                frame[frame["uniprot_id"].astype(str).isin(protein_set)], fixed_terms
            )
            for config_id, frame in first_frames.items()
        }
        validate_alignment(padded_first, split_map, fixed_terms, label_frame, namespace)

        for config in configs:
            for seed in seeds:
                pred = load_predictions(
                    predictions_path(predictions_dir, config["id"], namespace, seed)
                )
                pred = pred[pred["uniprot_id"].astype(str).isin(protein_set)]
                if set(pred["uniprot_id"].astype(str)) != protein_set:
                    raise ValueError(
                        f"{config['id']}/{namespace}: seed {seed} does not cover the common proteins"
                    )
                pred = pad_predictions(pred, fixed_terms)
                for split in ("val", "test"):
                    result = evaluate(
                        pred,
                        label_frame,
                        namespace,
                        split=split,
                        splits=split_map,
                        aupr_mode=aupr_mode,
                    )
                    rows.append(
                        {
                            "config": config["id"],
                            "name": config["name"],
                            "namespace": namespace,
                            "split": split,
                            "seed": int(seed),
                            "model_version": result["model"],
                            "fmax": result["fmax"],
                            "aupr": result["aupr"],
                            "smin": result["smin"],
                            "n_proteins": result["n_proteins"],
                            "n_terms": result["n_terms"],
                        }
                    )
    frame = pd.DataFrame(rows)[PER_SEED_COLUMNS]
    if not frame["model_version"].astype(str).str.len().gt(0).all():
        raise ValueError("predictions have an empty model_version")
    return frame


def summarize(per_seed: pd.DataFrame) -> pd.DataFrame:
    """Mean and std across seeds per config, namespace and split."""

    for column in PER_SEED_COLUMNS:
        if column not in per_seed.columns:
            raise ValueError(f"per-seed metrics have no '{column}' column")
    if per_seed.empty:
        raise ValueError("per-seed metrics are empty")
    rows = []
    keys = ["config", "name", "namespace", "split"]
    for (config, name, namespace, split), group in per_seed.groupby(keys, sort=False):
        protein_counts = set(group["n_proteins"].tolist())
        term_counts = set(group["n_terms"].tolist())
        if len(protein_counts) != 1 or len(term_counts) != 1:
            raise ValueError(f"{config}/{namespace}/{split}: n_proteins or n_terms changes across seeds")
        row = {"config": config, "name": name, "namespace": namespace, "split": split}
        for metric in ("fmax", "aupr", "smin"):
            mean, std = _mean_std(group[metric].tolist())
            row[f"{metric}_mean"] = round(mean, 6) if np.isfinite(mean) else mean
            row[f"{metric}_std"] = round(std, 6) if np.isfinite(std) else std
        row["n_seeds"] = int(group["seed"].nunique())
        row["n_proteins"] = int(group["n_proteins"].iloc[0])
        row["n_terms"] = int(group["n_terms"].iloc[0])
        rows.append(row)
    return pd.DataFrame(rows)[SUMMARY_COLUMNS]


def _format_mean_std(mean: float, std: float) -> str:
    if mean is None or not np.isfinite(mean):
        return "nan"
    if std is None or not np.isfinite(std):
        return f"{mean:.4f}"
    return f"{mean:.4f} ± {std:.4f}"


def ablation_table_markdown(summary: pd.DataFrame) -> str:
    lines = [
        "# PPD-19 — Bảng ablation: sequence / structure / PPI / fusion",
        "",
        "Nguồn: `experiments/ablation/results/metrics.csv`. Mỗi ô là mean ± std trên các seed.",
        "Metric chuẩn CAFA (PPD-18), AUPR micro, cùng tập protein và cùng tập GO term cho cả 4 cấu hình.",
        "Chỉ dùng val để chọn siêu tham số và chọn cấu hình; test ghi sau khi chọn.",
        "",
        "| Cấu hình | Tên | Namespace | Split | Fmax | AUPR | Smin | Số protein | Số GO term |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for row in summary.itertuples(index=False):
        lines.append(
            "| "
            + " | ".join(
                [
                    str(row.config),
                    str(row.name),
                    str(row.namespace),
                    str(row.split),
                    _format_mean_std(row.fmax_mean, row.fmax_std),
                    _format_mean_std(row.aupr_mean, row.aupr_std),
                    _format_mean_std(row.smin_mean, row.smin_std),
                    str(row.n_proteins),
                    str(row.n_terms),
                ]
            )
            + " |"
        )
    return "\n".join(lines) + "\n"


def select_best_config(summary: pd.DataFrame) -> dict:
    """Pick the config with the highest mean val Fmax across namespaces (val only)."""

    namespaces = summary["namespace"].nunique()
    rows = []
    for config, group in summary[summary["split"] == "val"].groupby("config", sort=False):
        if group["namespace"].nunique() != namespaces:
            continue
        scores = group["fmax_mean"].tolist()
        if not all(np.isfinite(value) for value in scores):
            continue
        rows.append(
            {
                "config": config,
                "val_fmax_mean": float(np.mean(scores)),
                "val_aupr_mean": float(np.mean(group["aupr_mean"].tolist())),
            }
        )
    if not rows:
        raise ValueError("no configuration has finite val Fmax for every namespace")
    best = rows[0]
    for row in rows[1:]:
        if row["val_fmax_mean"] > best["val_fmax_mean"]:
            best = row
    return best


def contribution_values(summary: pd.DataFrame) -> pd.DataFrame:
    """Differences of mean metrics: PPI = D - B, structure = B - A."""

    indexed = summary.set_index(["config", "namespace", "split"])
    rows = []
    for namespace in NAMESPACES:
        for split in ("val", "test"):
            def value(config_id: str, column: str) -> float:
                key = (config_id, namespace, split)
                if key not in indexed.index:
                    return float("nan")
                return float(indexed.loc[key, column])

            rows.append(
                {
                    "namespace": namespace,
                    "split": split,
                    "ppi_fmax": value("D", "fmax_mean") - value("B", "fmax_mean"),
                    "ppi_aupr": value("D", "aupr_mean") - value("B", "aupr_mean"),
                    "structure_fmax": value("B", "fmax_mean") - value("A", "fmax_mean"),
                    "structure_aupr": value("B", "aupr_mean") - value("A", "aupr_mean"),
                }
            )
    return pd.DataFrame(rows)


def _signed(value: float) -> str:
    if not np.isfinite(value):
        return "nan"
    return f"{value:+.4f}"


def contribution_markdown(summary: pd.DataFrame, configs: list[dict]) -> str:
    best = select_best_config(summary)
    contributions = contribution_values(summary)
    names = {config["id"]: f"{config['id']} — {config['name']}" for config in configs}
    lines = [
        "# PPD-19 — Đóng góp của nhánh cấu trúc và nhánh PPI",
        "",
        "Nguồn: `experiments/ablation/results/metrics.csv` (mean trên các seed, chỉ số của PPD-18).",
        "",
        "## 1. Cấu hình",
        "",
        "| Mã | Tên | Feature | Model |",
        "| --- | --- | --- | --- |",
    ]
    features = {
        "A": "ESM-2 8M embedding (mean pool)",
        "B": "DeepFRI embedding",
        "C": "node2vec trên PPI",
        "D": "DeepFRI embedding + PPI (GraphSAGE)",
    }
    models = {
        "A": "MLP 2 lớp",
        "B": "GO head của PPD-13",
        "C": "MLP 2 lớp",
        "D": "GraphSAGE của PPD-16",
    }
    for config in configs:
        lines.append(
            f"| {config['id']} | {config['name']} | {features.get(config['id'], '')} | "
            f"{models.get(config['id'], '')} |"
        )
    lines += [
        "",
        "## 2. Đóng góp từng nhánh (chênh lệch của mean)",
        "",
        "- Nhánh PPI: `D - B` (fusion trừ structure-only).",
        "- Nhánh cấu trúc: `B - A` (structure-only trừ sequence-only).",
        "",
        "| Namespace | Split | PPI (D − B): Fmax | PPI (D − B): AUPR | Cấu trúc (B − A): Fmax | Cấu trúc (B − A): AUPR |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for row in contributions.itertuples(index=False):
        lines.append(
            f"| {row.namespace} | {row.split} | {_signed(row.ppi_fmax)} | {_signed(row.ppi_aupr)} | "
            f"{_signed(row.structure_fmax)} | {_signed(row.structure_aupr)} |"
        )
    lines += [
        "",
        "## 3. Chọn cấu hình cho PPD-20",
        "",
        "Quy tắc: lấy mean Fmax trên val, trung bình 3 namespace; không dùng test để chọn.",
        "",
        "| Cấu hình | Tên | Val Fmax trung bình | Val AUPR trung bình |",
        "| --- | --- | --- | --- |",
    ]
    for config_id, group in summary[summary["split"] == "val"].groupby("config", sort=False):
        val_fmax = float(group["fmax_mean"].mean())
        val_aupr = float(group["aupr_mean"].mean())
        lines.append(
            f"| {config_id} | {names[config_id].split(' — ', 1)[-1]} | {val_fmax:.4f} | {val_aupr:.4f} |"
        )
    lines += [
        "",
        f"Chọn **{best['config']}** cho PPD-20 (mean val Fmax = {best['val_fmax_mean']:.4f}, "
        f"mean val AUPR = {best['val_aupr_mean']:.4f}).",
        "",
        "## 4. Kết luận",
        "",
    ]
    for namespace in NAMESPACES:
        test_row = contributions[
            (contributions["namespace"] == namespace) & (contributions["split"] == "test")
        ].iloc[0]
        lines.append(
            f"- {namespace} (test): PPI `D - B` Fmax {_signed(test_row['ppi_fmax'])}, "
            f"AUPR {_signed(test_row['ppi_aupr'])}; cấu trúc `B - A` Fmax "
            f"{_signed(test_row['structure_fmax'])}, AUPR {_signed(test_row['structure_aupr'])}."
        )
    lines += [
        "",
        "## 5. Giới hạn",
        "",
        "- Tập demo 100 protein, một split duy nhất của PPD-9, nên chênh lệch nhỏ không đủ kết luận khoa học.",
        "- Cả 4 cấu hình chỉ so trên 88 protein có trong đồ thị export (70 train / 10 val / 8 test) và cùng tập GO term.",
        "- Đồ thị demo rất thưa: 17 cạnh vô hướng, 69 node bậc 0; node bậc 0 có vector node2vec bằng 0.",
        "- Cấu hình A và B chọn siêu tham số trên 10 protein val (cùng 10 protein val với C/D); C và D chỉ có 70 protein train.",
        "- ESM-2 dùng bản nhỏ 8M (320 chiều); PPI-only dùng node2vec cổ điển (p = q = 1) học bằng skip-gram.",
        "- Fmax/AUPR/Smin tính bằng module PPD-18; AUPR micro; Fmax lúc chọn checkpoint chỉ tính trên term của model (khác với số báo cáo ở đây).",
        "- Chênh lệch trong mục 2 là hiệu của mean; không có khoảng tin cậy do chỉ 3 seed.",
        "",
    ]
    return "\n".join(lines)


def build_report(
    configs: list[dict],
    predictions_dir: Path,
    labels_path: Path,
    splits_path: Path,
    results_dir: Path,
    namespaces: tuple[str, ...] = NAMESPACES,
    seeds: tuple[int, ...] = (0, 1, 2),
    aupr_mode: str = "micro",
) -> dict:
    """Compute metrics and write metrics.csv, ablation_table.md, contribution.md."""

    per_seed = evaluate_predictions(
        configs,
        predictions_dir,
        labels_path,
        splits_path,
        namespaces=namespaces,
        seeds=seeds,
        aupr_mode=aupr_mode,
    )
    summary = summarize(per_seed)
    best = select_best_config(summary)
    results_dir = Path(results_dir)
    results_dir.mkdir(parents=True, exist_ok=True)
    summary.to_csv(results_dir / "metrics.csv", index=False)
    (results_dir / "ablation_table.md").write_text(
        ablation_table_markdown(summary), encoding="utf-8"
    )
    (results_dir / "contribution.md").write_text(
        contribution_markdown(summary, configs), encoding="utf-8"
    )
    return {
        "rows": len(summary),
        "best_config": best["config"],
        "val_fmax_mean": round(best["val_fmax_mean"], 6),
        "val_aupr_mean": round(best["val_aupr_mean"], 6),
        "metrics_csv": str(results_dir / "metrics.csv"),
        "table_md": str(results_dir / "ablation_table.md"),
        "contribution_md": str(results_dir / "contribution.md"),
    }

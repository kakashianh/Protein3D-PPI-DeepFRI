"""Load and check the PPD-15 graph exports for GNN training."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
import torch
from torch_geometric.data import Data

NAMESPACES = ("MF", "BP", "CC")
SPLITS = ("train", "val", "test")


@dataclass
class GraphDataset:
    """Training arrays of one exported graph and one GO namespace."""

    namespace: str
    x: torch.Tensor
    edge_index: torch.Tensor
    y: torch.Tensor
    terms: list[str]
    train_mask: torch.Tensor
    val_mask: torch.Tensor
    test_mask: torch.Tensor
    all_terms: list[str]

    @property
    def dim(self) -> int:
        return int(self.x.shape[1])

    @property
    def num_nodes(self) -> int:
        return int(self.x.shape[0])

    @property
    def num_undirected_edges(self) -> int:
        return int(self.edge_index.shape[1] // 2)


def export_dir(graph_root: Path, prefix: str, namespace: str) -> Path:
    namespace = namespace.upper()
    if namespace not in NAMESPACES:
        raise ValueError(f"unknown namespace {namespace!r}")
    path = Path(graph_root) / f"{prefix}-{namespace}"
    if not (path / "ppi_graph.pt").is_file():
        raise FileNotFoundError(
            f"missing graph export {path}; run graph_build.export --version {prefix}-{namespace} --namespace {namespace}"
        )
    return path


def load_export(path: Path) -> tuple[Data, dict, pd.DataFrame]:
    """Load `ppi_graph.pt`, `meta.json` and `node_index.parquet`, then check them."""
    path = Path(path)
    if path.is_dir():
        path = path / "ppi_graph.pt"
    data = torch.load(path, weights_only=False)
    directory = path.parent
    meta = json.loads((directory / "meta.json").read_text(encoding="utf-8"))
    node_index = pd.read_parquet(directory / "node_index.parquet")
    validate_export(data, meta, node_index)
    return data, meta, node_index


def validate_export(data: Data, meta: dict, node_index: pd.DataFrame) -> None:
    n = int(data.num_nodes)
    if n < 1:
        raise ValueError("export has no nodes")
    if list(node_index.columns) != ["uniprot_id", "node_idx", "split", "in_mvp"]:
        raise ValueError(f"unexpected node_index columns: {list(node_index.columns)}")
    if len(node_index) != n or list(node_index["node_idx"]) != list(range(n)):
        raise ValueError("node_index does not match the node count")
    if node_index["uniprot_id"].duplicated().any():
        raise ValueError("node_index has duplicate uniprot_id values")
    if data.x.ndim != 2 or tuple(data.x.shape) != (n, data.x.shape[1]) or data.x.dtype != torch.float32:
        raise ValueError("x must be a float32 matrix with one row per node")
    if not torch.isfinite(data.x).all():
        raise ValueError("x has non-finite values")
    edge_index = data.edge_index
    if edge_index.dtype != torch.int64 or edge_index.ndim != 2 or edge_index.shape[0] != 2:
        raise ValueError("edge_index must be int64 with shape [2, E]")
    if edge_index.shape[1]:
        if int(edge_index.min()) < 0 or int(edge_index.max()) >= n:
            raise ValueError("edge_index has an out-of-range node index")
        if bool((edge_index[0] == edge_index[1]).any()):
            raise ValueError("edge_index has a self-loop")
    terms = list(meta.get("go_terms", []))
    if len(terms) != len(set(terms)):
        raise ValueError("meta.json has duplicate GO terms")
    if data.y.ndim != 2 or tuple(data.y.shape) != (n, len(terms)) or data.y.dtype != torch.float32:
        raise ValueError("y must be float32 with shape [N, number of GO terms]")
    if not torch.isfinite(data.y).all() or ((data.y != 0) & (data.y != 1)).any():
        raise ValueError("y must contain only 0 and 1")
    missing_split = int((node_index["split"].astype(str) == "").sum())
    for split in SPLITS:
        mask = getattr(data, f"{split}_mask")
        expected = node_index["split"].astype(str).eq(split).to_numpy()
        if mask.dtype != torch.bool or tuple(mask.shape) != (n,):
            raise ValueError(f"{split}_mask must be bool with shape [N]")
        if (mask.numpy() != expected).any():
            raise ValueError(f"{split}_mask does not match node_index split column")
    total = int(data.train_mask.sum()) + int(data.val_mask.sum()) + int(data.test_mask.sum())
    if total != n - missing_split:
        raise ValueError("split masks do not cover the node split mapping")


def prepare_dataset(
    data: Data,
    terms: list[str],
    namespace: str,
    min_positives: int = 3,
) -> GraphDataset:
    """Select GO terms with at least `min_positives` train positives."""
    if min_positives < 1:
        raise ValueError(f"min_positives must be at least 1, got {min_positives}")
    if not bool(data.train_mask.any()):
        raise ValueError(f"{namespace}: train split is empty")
    if not bool(data.val_mask.any()):
        raise ValueError(f"{namespace}: val split is empty")
    all_terms = list(terms)
    if len(all_terms) != data.y.shape[1]:
        raise ValueError(
            f"{namespace}: {len(all_terms)} GO terms but y has {data.y.shape[1]} columns"
        )
    counts = data.y[data.train_mask].sum(dim=0)
    keep = [index for index, count in enumerate(counts.tolist()) if count >= min_positives]
    if not keep:
        raise ValueError(f"{namespace}: no GO term has at least {min_positives} train positives")
    selected = [all_terms[index] for index in keep]
    return GraphDataset(
        namespace=namespace.upper(),
        x=data.x.float(),
        edge_index=data.edge_index.long(),
        y=data.y[:, keep].float(),
        terms=selected,
        train_mask=data.train_mask.bool(),
        val_mask=data.val_mask.bool(),
        test_mask=data.test_mask.bool(),
        all_terms=all_terms,
    )


def load_dataset(
    graph_root: Path,
    prefix: str,
    namespace: str,
    min_positives: int = 3,
) -> tuple[GraphDataset, dict, pd.DataFrame]:
    """Load one namespace export and prepare the training dataset."""
    data, meta, node_index = load_export(export_dir(graph_root, prefix, namespace))
    if str(meta.get("namespace", "")).upper() != namespace.upper():
        raise ValueError(f"export namespace {meta.get('namespace')!r} does not match {namespace!r}")
    dataset = prepare_dataset(
        data,
        list(meta.get("go_terms", [])),
        namespace,
        min_positives=min_positives,
    )
    return dataset, meta, node_index

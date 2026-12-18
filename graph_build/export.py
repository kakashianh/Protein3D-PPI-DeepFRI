"""Export the JanusGraph PPI graph to a PyTorch Geometric `Data` object (PPD-15)."""

from __future__ import annotations

import argparse
import json
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, Mapping

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import torch
from torch_geometric.data import Data

from graph.queries import subgraph

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "ingestion" / "data"
DEFAULT_EXPORTS_DIR = REPO_ROOT / "graph" / "exports"
DEFAULT_EMBEDDINGS = DATA_DIR / "processed" / "deepfri_batch" / "embeddings"
DEFAULT_SPLITS = DATA_DIR / "processed" / "splits" / "splits.parquet"
DEFAULT_LABELS = DATA_DIR / "processed" / "splits" / "go_annotations_filtered.parquet"
DEFAULT_VERSION = "v1.0-demo100"

NAMESPACES = ("MF", "BP", "CC")
SPLITS = ("train", "val", "test")
MIN_SCORE = 700
MAX_SCORE = 999


def _read_parquet(path: Path, columns: list[str] | None = None) -> pd.DataFrame:
    path = Path(path)
    if path.is_dir():
        files = sorted(path.rglob("*.parquet"))
        if not files:
            raise FileNotFoundError(f"no parquet file in {path}")
        frames = []
        for file in files:
            frame = pq.ParquetFile(file).read(columns=columns).to_pandas()
            # Partition folders such as `model_name=DeepFRI-GCN-MF` hold no column of their own.
            for part in file.parent.parts:
                if "=" in part:
                    key, value = part.split("=", 1)
                    if key not in frame.columns and (columns is None or key in columns):
                        frame[key] = value
            frames.append(frame)
        return pd.concat(frames, ignore_index=True)
    return pq.read_table(path, columns=columns).to_pandas()


def check_namespace(namespace: str) -> str:
    namespace = str(namespace).upper()
    if namespace not in NAMESPACES:
        raise ValueError(f"unknown namespace {namespace!r}; expected one of {', '.join(NAMESPACES)}")
    return namespace


def normalize_score(score: float) -> float:
    """Map a STRING combined score (700-999) to [0, 1]."""
    return float(min(1.0, max(0.0, (float(score) - MIN_SCORE) / (MAX_SCORE - MIN_SCORE))))


def load_embeddings(path: Path, namespace: str = "MF") -> tuple[dict[str, np.ndarray], dict]:
    """Return `{uniprot_id: float32 vector}` and version info for one namespace."""
    namespace = check_namespace(namespace)
    frame = _read_parquet(path)
    if "model_name" not in frame.columns:
        raise ValueError(f"embedding table {path} has no model_name column")
    suffix = frame["model_name"].astype(str).str.rsplit("-", n=1).str[-1].str.upper()
    frame = frame[suffix == namespace]
    if frame.empty:
        raise ValueError(f"no embedding found for namespace {namespace}")
    frame = frame.sort_values("uniprot_id")
    if frame["uniprot_id"].duplicated().any():
        raise ValueError(f"namespace {namespace} has duplicate uniprot_id values")
    embeddings: dict[str, np.ndarray] = {}
    for row in frame.itertuples(index=False):
        vector = np.asarray(row.embedding, dtype=np.float32).ravel()
        if not np.isfinite(vector).all():
            raise ValueError(f"embedding of {row.uniprot_id} has non-finite values")
        embeddings[str(row.uniprot_id)] = vector
    info = {"namespace": namespace}
    for column in ("dataset_version", "inference_version", "structure_source"):
        if column in frame.columns:
            info[column] = sorted({str(value) for value in frame[column].dropna()})
    return embeddings, info


def load_splits(path: Path) -> dict[str, str]:
    """Map uniprot_id -> split (`train`, `val` or `test`)."""
    frame = _read_parquet(path, ["uniprot_id", "split"])
    splits: dict[str, str] = {}
    for uniprot_id, split in zip(frame["uniprot_id"], frame["split"]):
        uniprot_id, split = str(uniprot_id), str(split)
        if split not in SPLITS:
            raise ValueError(f"unknown split {split!r} for {uniprot_id}")
        other = splits.setdefault(uniprot_id, split)
        if other != split:
            raise ValueError(f"protein {uniprot_id} is in more than one split")
    return splits


def load_labels(path: Path, namespace: str) -> tuple[dict[str, set[str]], list[str]]:
    """Return positive GO labels per protein and the sorted GO term list."""
    namespace = check_namespace(namespace)
    frame = _read_parquet(path)
    frame = frame[frame["namespace"].astype(str).str.upper() == namespace]
    if "is_negative" in frame.columns:
        frame = frame[~frame["is_negative"].eq(True)]
    labels: dict[str, set[str]] = {}
    for uniprot_id, go_id in zip(frame["uniprot_id"], frame["go_id"]):
        labels.setdefault(str(uniprot_id), set()).add(str(go_id))
    terms = sorted({go_id for values in labels.values() for go_id in values})
    return labels, terms


def build_data(
    nodes: Iterable[Mapping],
    edges: Iterable[Mapping],
    embeddings: Mapping[str, np.ndarray],
    splits: Mapping[str, str] | None = None,
    labels: Mapping[str, set[str]] | None = None,
    terms: list[str] | None = None,
    namespace: str = "MF",
) -> tuple[Data, pd.DataFrame, dict]:
    """Build a PyG `Data` object from graph nodes, edges and node embeddings.

    Nodes without an embedding are dropped; their edges are dropped too.
    Edges are undirected: both `(i, j)` and `(j, i)` are written and sorted.
    Node indices follow sorted `uniprot_id`, so the same input gives the same output.
    """
    namespace = check_namespace(namespace)
    node_map: dict[str, Mapping] = {}
    for node in nodes:
        uid = str(node["uniprot_id"])
        if uid in node_map:
            raise ValueError(f"duplicate node {uid}")
        node_map[uid] = node
    if not node_map:
        raise ValueError("graph has no nodes")

    kept = sorted(uid for uid in node_map if uid in embeddings)
    if not kept:
        raise ValueError("no graph node has an embedding")
    dropped_nodes = sorted(uid for uid in node_map if uid not in embeddings)
    index = {uid: position for position, uid in enumerate(kept)}

    dim = None
    rows = []
    for uid in kept:
        vector = np.asarray(embeddings[uid], dtype=np.float32).ravel()
        if dim is None:
            dim = int(vector.shape[0])
        elif vector.shape[0] != dim:
            raise ValueError(f"embedding of {uid} has {vector.shape[0]} dims, expected {dim}")
        if not np.isfinite(vector).all():
            raise ValueError(f"embedding of {uid} has non-finite values")
        rows.append(vector)
    x = torch.from_numpy(np.stack(rows).astype(np.float32))

    unique_pairs: dict[tuple[str, str], int] = {}
    source_edges = 0
    self_loops = 0
    duplicates = 0
    for edge in edges:
        source_edges += 1
        raw_a, raw_b = str(edge["protein_a"]), str(edge["protein_b"])
        if raw_a not in node_map or raw_b not in node_map:
            raise ValueError(f"edge ({raw_a}, {raw_b}) has an endpoint that is not a node")
        if raw_a == raw_b:
            self_loops += 1
            continue
        a, b = sorted((raw_a, raw_b))
        score = int(edge["score"])
        if (a, b) in unique_pairs:
            duplicates += 1
            unique_pairs[(a, b)] = max(unique_pairs[(a, b)], score)
        else:
            unique_pairs[(a, b)] = score

    kept_edges: list[tuple[int, int, int]] = []
    dropped_edges = 0
    for (a, b), score in sorted(unique_pairs.items()):
        if a in index and b in index:
            kept_edges.append((index[a], index[b], score))
        else:
            dropped_edges += 1
    if len(kept) + len(dropped_nodes) != len(node_map):
        raise ValueError("node count does not match the source graph")
    if len(kept_edges) + dropped_edges + self_loops + duplicates != source_edges:
        raise ValueError("edge count does not match the source graph")

    directed: list[tuple[int, int, float]] = []
    for i, j, score in kept_edges:
        weight = normalize_score(score)
        directed.append((i, j, weight))
        directed.append((j, i, weight))
    directed.sort(key=lambda item: (item[0], item[1]))
    if directed:
        sources = [item[0] for item in directed]
        targets = [item[1] for item in directed]
        edge_index = torch.tensor([sources, targets], dtype=torch.int64)
        edge_attr = torch.tensor([[item[2]] for item in directed], dtype=torch.float32)
    else:
        edge_index = torch.empty((2, 0), dtype=torch.int64)
        edge_attr = torch.empty((0, 1), dtype=torch.float32)

    if labels is not None:
        if terms is None:
            terms = sorted({go_id for values in labels.values() for go_id in values})
        term_index = {term: position for position, term in enumerate(terms)}
        y_array = np.zeros((len(kept), len(terms)), dtype=np.float32)
        for row, uid in enumerate(kept):
            for go_id in labels.get(uid, set()):
                column = term_index.get(go_id)
                if column is not None:
                    y_array[row, column] = 1.0
        y = torch.from_numpy(y_array)
    else:
        terms = []
        y = torch.zeros((len(kept), 0), dtype=torch.float32)

    splits = splits or {}
    masks = {}
    for split in SPLITS:
        values = [uid for uid in kept if splits.get(uid) == split]
        mask = torch.zeros(len(kept), dtype=torch.bool)
        if values:
            mask[[index[uid] for uid in values]] = True
        masks[split] = mask
    missing_split = sum(1 for uid in kept if uid not in splits)

    degrees = [0] * len(kept)
    for i, j, _ in kept_edges:
        degrees[i] += 1
        degrees[j] += 1
    isolated = sum(1 for degree in degrees if degree == 0)

    data = Data(
        x=x,
        edge_index=edge_index,
        edge_attr=edge_attr,
        y=y,
        train_mask=masks["train"],
        val_mask=masks["val"],
        test_mask=masks["test"],
        num_nodes=len(kept),
    )
    node_index = pd.DataFrame(
        {
            "uniprot_id": kept,
            "node_idx": np.arange(len(kept), dtype=np.int64),
            "split": [splits.get(uid, "") for uid in kept],
            "in_mvp": [bool(node_map[uid].get("in_mvp", False)) for uid in kept],
        }
    )
    stats = {
        "namespace": namespace,
        "source_node_count": len(node_map),
        "node_count": len(kept),
        "dropped_node_count": len(dropped_nodes),
        "dropped_nodes": dropped_nodes,
        "source_edge_count": source_edges,
        "undirected_edge_count": len(kept_edges),
        "directed_edge_count": len(directed),
        "dropped_edge_count": dropped_edges,
        "self_loops_skipped": self_loops,
        "duplicate_edges_merged": duplicates,
        "isolated_node_count": isolated,
        "embedding_dim": int(dim or 0),
        "term_count": len(terms),
        "terms": list(terms),
        "missing_split_count": missing_split,
        "train_count": int(masks["train"].sum()),
        "val_count": int(masks["val"].sum()),
        "test_count": int(masks["test"].sum()),
    }
    validate_data(data, stats)
    return data, node_index, stats


def validate_data(data: Data, stats: Mapping) -> None:
    """Check shapes, dtypes, edge values and masks of an exported `Data`."""
    n = int(stats["node_count"])
    e = int(stats["directed_edge_count"])
    if data.num_nodes != n:
        raise ValueError(f"num_nodes is {data.num_nodes}, expected {n}")
    if tuple(data.x.shape) != (n, int(stats["embedding_dim"])):
        raise ValueError(f"x has shape {tuple(data.x.shape)}, expected ({n}, {stats['embedding_dim']})")
    if data.x.dtype != torch.float32 or not torch.isfinite(data.x).all():
        raise ValueError("x must be float32 with finite values")
    if tuple(data.edge_index.shape) != (2, e):
        raise ValueError(f"edge_index has shape {tuple(data.edge_index.shape)}, expected (2, {e})")
    if data.edge_index.dtype != torch.int64 or tuple(data.edge_attr.shape) != (e, 1):
        raise ValueError("edge_index must be int64 and edge_attr must have shape (E, 1)")
    if data.edge_attr.dtype != torch.float32 or not torch.isfinite(data.edge_attr).all():
        raise ValueError("edge_attr must be float32 with finite values")
    if e and ((data.edge_attr < 0).any() or (data.edge_attr > 1).any()):
        raise ValueError("edge_attr must be in [0, 1]")
    if data.y.dtype != torch.float32 or data.y.shape[0] != n:
        raise ValueError("y must be float32 with one row per node")
    if data.y.shape[1] != int(stats["term_count"]):
        raise ValueError("y has the wrong number of GO terms")
    if not torch.isfinite(data.y).all() or ((data.y != 0) & (data.y != 1)).any():
        raise ValueError("y must contain only 0 and 1")

    if e:
        src, dst = data.edge_index
        if int(src.min()) < 0 or int(dst.min()) < 0 or int(src.max()) >= n or int(dst.max()) >= n:
            raise ValueError("edge_index has an out-of-range node index")
        pairs = list(zip(src.tolist(), dst.tolist()))
        pair_set = set(pairs)
        if any(a == b for a, b in pairs):
            raise ValueError("edge_index has a self-loop")
        if len(pair_set) != len(pairs):
            raise ValueError("edge_index has duplicate directed edges")
        if any((b, a) not in pair_set for a, b in pairs):
            raise ValueError("edge_index is not symmetric")
        if pairs != sorted(pairs):
            raise ValueError("edge_index is not sorted by (src, dst)")
        weights = {(a, b): weight for (a, b), weight in zip(pairs, data.edge_attr[:, 0].tolist())}
        if any(abs(weights[(a, b)] - weights[(b, a)]) > 1e-7 for a, b in pairs):
            raise ValueError("edge_attr differs between the two directions")

    masks = [data.train_mask, data.val_mask, data.test_mask]
    for mask in masks:
        if mask.dtype != torch.bool or tuple(mask.shape) != (n,):
            raise ValueError("split masks must be bool tensors with shape (N,)")
    total_masked = sum(int(mask.sum()) for mask in masks)
    if total_masked > n or any(
        int((masks[i] & masks[j]).sum()) > 0 for i in range(3) for j in range(i + 1, 3)
    ):
        raise ValueError("split masks overlap")
    if total_masked != n - int(stats["missing_split_count"]):
        raise ValueError("split masks do not match the node split mapping")


def export_graph(
    version: str = DEFAULT_VERSION,
    namespace: str = "MF",
    exports_dir: Path = DEFAULT_EXPORTS_DIR,
    embeddings_path: Path = DEFAULT_EMBEDDINGS,
    splits_path: Path = DEFAULT_SPLITS,
    labels_path: Path = DEFAULT_LABELS,
    url: str | None = None,
) -> dict:
    """Query JanusGraph and write `ppi_graph.pt`, `node_index.parquet`, `meta.json`."""
    namespace = check_namespace(namespace)
    started = time.perf_counter()
    graph = subgraph(None, url=url)
    query_seconds = time.perf_counter() - started
    embeddings, embedding_info = load_embeddings(embeddings_path, namespace)
    splits = load_splits(splits_path)
    labels, terms = load_labels(labels_path, namespace)

    data, node_index, stats = build_data(
        graph["nodes"],
        graph["edges"],
        embeddings,
        splits=splits,
        labels=labels,
        terms=terms,
        namespace=namespace,
    )

    out_dir = Path(exports_dir) / version
    out_dir.mkdir(parents=True, exist_ok=True)
    torch.save(data, out_dir / "ppi_graph.pt")
    node_index.to_parquet(out_dir / "node_index.parquet", index=False)
    (out_dir / "missing_embeddings.txt").write_text(
        "\n".join(stats["dropped_nodes"]) + ("\n" if stats["dropped_nodes"] else ""), encoding="utf-8"
    )
    elapsed = time.perf_counter() - started
    meta = {
        "version": version,
        "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "namespace": namespace,
        "embedding_dim": stats["embedding_dim"],
        "embedding_info": embedding_info,
        "source_node_count": stats["source_node_count"],
        "source_edge_count": stats["source_edge_count"],
        "node_count": stats["node_count"],
        "undirected_edge_count": stats["undirected_edge_count"],
        "directed_edge_count": stats["directed_edge_count"],
        "dropped_node_count": stats["dropped_node_count"],
        "dropped_edge_count": stats["dropped_edge_count"],
        "self_loops_skipped": stats["self_loops_skipped"],
        "duplicate_edges_merged": stats["duplicate_edges_merged"],
        "isolated_node_count": stats["isolated_node_count"],
        "train_count": stats["train_count"],
        "val_count": stats["val_count"],
        "test_count": stats["test_count"],
        "term_count": stats["term_count"],
        "go_terms": stats["terms"],
        "score_normalization": f"(score - {MIN_SCORE}) / ({MAX_SCORE} - {MIN_SCORE}), clipped to [0, 1]",
        "query_seconds": round(query_seconds, 3),
        "elapsed_seconds": round(elapsed, 3),
    }
    (out_dir / "meta.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return {
        "version": version,
        "output_dir": str(out_dir),
        "namespace": namespace,
        "node_count": stats["node_count"],
        "undirected_edge_count": stats["undirected_edge_count"],
        "directed_edge_count": stats["directed_edge_count"],
        "source_node_count": stats["source_node_count"],
        "source_edge_count": stats["source_edge_count"],
        "dropped_node_count": stats["dropped_node_count"],
        "dropped_edge_count": stats["dropped_edge_count"],
        "isolated_node_count": stats["isolated_node_count"],
        "train_count": stats["train_count"],
        "val_count": stats["val_count"],
        "test_count": stats["test_count"],
        "term_count": stats["term_count"],
        "embedding_dim": stats["embedding_dim"],
        "query_seconds": round(query_seconds, 3),
        "elapsed_seconds": round(elapsed, 3),
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="graph_build.export",
        description="Export the JanusGraph PPI graph to a PyTorch Geometric Data file.",
    )
    parser.add_argument("--version", default=DEFAULT_VERSION)
    parser.add_argument("--namespace", default="MF", help="Embedding namespace: MF, BP or CC.")
    parser.add_argument("--exports-dir", type=Path, default=DEFAULT_EXPORTS_DIR)
    parser.add_argument("--embeddings", type=Path, default=DEFAULT_EMBEDDINGS)
    parser.add_argument("--splits", type=Path, default=DEFAULT_SPLITS)
    parser.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    parser.add_argument("--url", default=None)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    summary = export_graph(
        version=args.version,
        namespace=args.namespace,
        exports_dir=args.exports_dir,
        embeddings_path=args.embeddings,
        splits_path=args.splits,
        labels_path=args.labels,
        url=args.url,
    )
    print(json.dumps(summary, indent=2, sort_keys=True, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Leiden/Louvain clustering on the PPD-15 PPI graph (PPD-17)."""

from __future__ import annotations

import json
import math
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import igraph as ig
import leidenalg as leidenalg
import networkx as nx
import numpy as np
import pandas as pd
import torch
from community import community_louvain

CLUSTER_COLUMNS = [
    "cluster_id",
    "uniprot_id",
    "gene_name",
    "size_cluster",
    "degree",
    "has_disease_gene",
]
STATS_COLUMNS = [
    "cluster_id",
    "size",
    "density",
    "n_disease_genes",
    "disease_ratio",
    "top_go_terms",
    "is_abnormal",
    "reason",
]
WEIGHT_COLUMNS = ["protein_a", "protein_b", "cosine", "score_norm", "weight"]
COMPARISON_COLUMNS = [
    "method",
    "alpha",
    "resolution",
    "n_runs",
    "seed",
    "n_clusters",
    "largest_cluster",
    "n_small_clusters",
    "modularity",
]

MIN_CLUSTER_SIZE = 3
ABNORMAL_MIN_SIZE = 10
ABNORMAL_MIN_DISEASE_RATIO = 0.3
ABNORMAL_LOW_DENSITY_MIN_DISEASE_GENES = 3
ABNORMAL_SHARED_DISEASE_MIN_GENES = 5
DEFAULT_ALPHAS = (0.0, 0.5, 1.0)


def _normalize_uid(value) -> str:
    return str(value).strip()


def load_export(
    graph_root: Path, version: str, namespace: str
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, pd.DataFrame, dict]:
    """Load `ppi_graph.pt`, `node_index.parquet` and `meta.json` of one export."""
    namespace = str(namespace).upper()
    directory = Path(graph_root) / f"{version}-{namespace}"
    graph_file = directory / "ppi_graph.pt"
    if not graph_file.is_file():
        raise FileNotFoundError(f"missing graph export {graph_file}; run graph_build.export first")
    data = torch.load(graph_file, weights_only=False)
    node_index = pd.read_parquet(directory / "node_index.parquet")
    meta = json.loads((directory / "meta.json").read_text(encoding="utf-8"))
    if str(meta.get("namespace", "")).upper() != namespace:
        raise ValueError(
            f"export namespace {meta.get('namespace')!r} does not match {namespace!r}"
        )
    if list(node_index.columns) != ["uniprot_id", "node_idx", "split", "in_mvp"]:
        raise ValueError(f"unexpected node_index columns: {list(node_index.columns)}")
    n = int(data.num_nodes)
    if len(node_index) != n or list(node_index["node_idx"]) != list(range(n)):
        raise ValueError("node_index does not match the node count")
    if node_index["uniprot_id"].duplicated().any():
        raise ValueError("node_index has duplicate uniprot_id values")
    try:
        embedding_dim = int(meta.get("embedding_dim"))
    except (TypeError, ValueError) as error:
        raise ValueError("meta.json has no valid embedding_dim") from error
    if tuple(data.x.shape) != (n, embedding_dim):
        raise ValueError("x shape does not match meta.json embedding_dim")
    if not torch.isfinite(data.x).all():
        raise ValueError("x has non-finite values")
    edge_index = data.edge_index
    if edge_index.ndim != 2 or edge_index.shape[0] != 2:
        raise ValueError("edge_index must have shape [2, E]")
    edge_attr = data.edge_attr
    if tuple(edge_attr.shape) != (edge_index.shape[1], 1):
        raise ValueError("edge_attr must have shape [E, 1]")
    if not torch.isfinite(edge_attr).all():
        raise ValueError("edge_attr has non-finite values")
    if edge_attr.numel() and ((edge_attr < 0).any() or (edge_attr > 1).any()):
        raise ValueError("edge_attr must be in [0, 1]")
    if edge_index.shape[1]:
        if int(edge_index.min()) < 0 or int(edge_index.max()) >= n:
            raise ValueError("edge_index has an out-of-range node index")
        if bool((edge_index[0] == edge_index[1]).any()):
            raise ValueError("edge_index has a self-loop")
    return data.x, edge_index, edge_attr, node_index, meta


def load_gene_names(proteins_path: Path) -> dict[str, str]:
    """Map uniprot_id -> gene_name from `proteins` parquet file or folder."""
    path = Path(proteins_path)
    if not path.exists():
        raise FileNotFoundError(f"missing proteins table {path}")
    files = sorted(path.rglob("*.parquet")) if path.is_dir() else [path]
    if not files:
        raise FileNotFoundError(f"no parquet file in {path}")
    frames = []
    for file in files:
        frame = pd.read_parquet(file, columns=["uniprot_id", "gene_name"])
        frames.append(frame)
    table = pd.concat(frames, ignore_index=True)
    names: dict[str, str] = {}
    for uniprot_id, gene_name in zip(table["uniprot_id"], table["gene_name"]):
        uid = _normalize_uid(uniprot_id)
        if uid in names:
            continue
        if gene_name is None or (isinstance(gene_name, float) and pd.isna(gene_name)):
            names[uid] = ""
        else:
            names[uid] = str(gene_name).strip()
    return names


def load_positive_labels(labels_path: Path, namespace: str | None = None) -> dict[str, set[str]]:
    """Map uniprot_id -> positive GO terms (true labels, not predictions).

    When `namespace` is given, only labels of that GO namespace are kept so
    `top_go_terms` does not mix MF, BP and CC terms.
    """
    path = Path(labels_path)
    if not path.is_file():
        raise FileNotFoundError(f"missing GO labels {path}")
    frame = pd.read_parquet(path)
    for column in ("uniprot_id", "go_id", "is_negative"):
        if column not in frame.columns:
            raise ValueError(f"labels table {path} has no column {column}")
    if namespace is not None:
        namespace = str(namespace).upper()
        if "namespace" not in frame.columns:
            raise ValueError(f"labels table {path} has no namespace column")
        frame = frame[frame["namespace"].astype(str).str.upper() == namespace]
    frame = frame[~frame["is_negative"].eq(True)]
    labels: dict[str, set[str]] = {}
    for uniprot_id, go_id in zip(frame["uniprot_id"], frame["go_id"]):
        labels.setdefault(_normalize_uid(uniprot_id), set()).add(str(go_id))
    return labels


def compute_edge_weights(
    x: torch.Tensor,
    edge_index: torch.Tensor,
    edge_attr: torch.Tensor,
    node_index: pd.DataFrame,
    alpha: float = 0.5,
) -> pd.DataFrame:
    """Compute undirected edge weights: alpha * cosine[0,1] + (1 - alpha) * score."""
    alpha = float(alpha)
    if not math.isfinite(alpha) or not 0.0 <= alpha <= 1.0:
        raise ValueError(f"alpha must be in [0, 1], got {alpha}")
    features = np.asarray(x.detach().cpu().numpy(), dtype=np.float64)
    if features.ndim != 2 or features.shape[0] != len(node_index):
        raise ValueError("x must be a matrix with one row per node")
    if not np.isfinite(features).all():
        raise ValueError("x has non-finite values")
    norms = np.linalg.norm(features, axis=1)
    if (norms == 0).any():
        raise ValueError("x has a zero-norm embedding; cosine is undefined")
    edge_index = np.asarray(edge_index.detach().cpu().numpy(), dtype=np.int64)
    scores = np.asarray(edge_attr.detach().cpu().numpy(), dtype=np.float64).reshape(-1)
    if edge_index.ndim != 2 or edge_index.shape[0] != 2 or edge_index.shape[1] != scores.shape[0]:
        raise ValueError("edge_index and edge_attr have different sizes")
    if scores.size and (not np.isfinite(scores).all() or (scores < -1e-7).any() or (scores > 1 + 1e-7).any()):
        raise ValueError("edge_attr score must be finite and in [0, 1]")

    node_ids = [_normalize_uid(value) for value in node_index["uniprot_id"]]
    if len(set(node_ids)) != len(node_ids):
        raise ValueError("node_index has duplicate uniprot_id values")
    if "node_idx" in node_index.columns and list(node_index["node_idx"]) != list(range(len(node_index))):
        raise ValueError("node_index node_idx must be 0..N-1 in order")
    directed: dict[tuple[int, int], float] = {}
    for src, dst, score in zip(edge_index[0], edge_index[1], scores):
        src, dst = int(src), int(dst)
        if src == dst:
            raise ValueError("edge_index has a self-loop")
        if (src, dst) in directed:
            raise ValueError("edge_index has duplicate directed edges")
        directed[(src, dst)] = float(score)
    if any((dst, src) not in directed for src, dst in directed):
        raise ValueError("edge_index is not symmetric")
    for (src, dst), score in directed.items():
        if abs(score - directed[(dst, src)]) > 1e-6:
            raise ValueError("edge_attr differs between the two directions")

    rows = []
    for (src, dst), score in directed.items():
        if src > dst:
            continue
        raw_cosine = float(features[src] @ features[dst] / (norms[src] * norms[dst]))
        raw_cosine = max(-1.0, min(1.0, raw_cosine))
        cosine = (raw_cosine + 1.0) / 2.0
        score_norm = max(0.0, min(1.0, float(score)))
        weight = max(0.0, min(1.0, alpha * cosine + (1.0 - alpha) * score_norm))
        rows.append(
            {
                "protein_a": node_ids[src],
                "protein_b": node_ids[dst],
                "cosine": cosine,
                "score_norm": score_norm,
                "weight": weight,
            }
        )
    frame = pd.DataFrame(rows, columns=WEIGHT_COLUMNS)
    if not frame.empty:
        frame = frame.sort_values(["protein_a", "protein_b"]).reset_index(drop=True)
        if not np.isfinite(frame[["cosine", "score_norm", "weight"]].to_numpy()).all():
            raise ValueError("edge weights contain non-finite values")
        if ((frame[["cosine", "score_norm", "weight"]] < 0).any().any()
                or (frame[["cosine", "score_norm", "weight"]] > 1).any().any()):
            raise ValueError("edge weights must be in [0, 1]")
        if frame.duplicated(["protein_a", "protein_b"]).any():
            raise ValueError("duplicate undirected edges")
    return frame


def build_graph(node_ids: list[str], edge_weights: pd.DataFrame) -> ig.Graph:
    """Build a weighted undirected `igraph.Graph` that keeps isolated nodes."""
    node_ids = [_normalize_uid(value) for value in node_ids]
    if len(set(node_ids)) != len(node_ids):
        raise ValueError("node ids must be unique")
    missing = [column for column in WEIGHT_COLUMNS if column not in edge_weights.columns]
    if missing:
        raise ValueError(f"edge_weight table is missing columns: {missing}")
    index = {uid: position for position, uid in enumerate(node_ids)}
    edges = []
    weights = []
    seen = set()
    for row in edge_weights.itertuples(index=False):
        a, b = _normalize_uid(row.protein_a), _normalize_uid(row.protein_b)
        if a not in index or b not in index:
            raise ValueError(f"edge ({a}, {b}) has an endpoint that is not a node")
        if a == b:
            raise ValueError(f"self-loop on {a}")
        pair = tuple(sorted((a, b)))
        if pair in seen:
            raise ValueError(f"duplicate edge {pair}")
        weight = float(row.weight)
        if not math.isfinite(weight) or not 0.0 <= weight <= 1.0:
            raise ValueError(f"edge weight must be in [0, 1], got {weight}")
        seen.add(pair)
        edges.append((index[a], index[b]))
        weights.append(weight)
    graph = ig.Graph(n=len(node_ids), edges=edges, directed=False)
    graph.vs["name"] = node_ids
    graph.es["weight"] = weights
    return graph


def _validate_weighted_graph(graph: ig.Graph) -> None:
    if not isinstance(graph, ig.Graph):
        raise ValueError("graph must be an igraph.Graph")
    if graph.is_directed():
        raise ValueError("graph must be undirected")
    if "weight" not in graph.es.attributes():
        raise ValueError("graph edges must have a weight attribute")
    weights = np.asarray(graph.es["weight"], dtype=np.float64)
    if not np.isfinite(weights).all() or ((weights < 0) | (weights > 1)).any():
        raise ValueError("graph edge weights must be finite and in [0, 1]")


def leiden_clusters(
    graph: ig.Graph, resolution: float = 1.0, seed: int = 0, n_runs: int = 10
) -> dict:
    """Run Leiden RBConfiguration for `n_runs` seeds; keep the best modularity."""
    _validate_weighted_graph(graph)
    resolution = float(resolution)
    if not math.isfinite(resolution) or resolution <= 0:
        raise ValueError(f"resolution must be positive, got {resolution}")
    if int(seed) < 0:
        raise ValueError(f"seed must not be negative, got {seed}")
    if int(n_runs) < 1:
        raise ValueError(f"n_runs must be at least 1, got {n_runs}")
    n_runs = int(n_runs)
    best_membership = None
    best_modularity = -math.inf
    best_seed = int(seed)
    modularities = []
    cluster_counts = []
    unique = set()
    for run_seed in range(int(seed), int(seed) + n_runs):
        partition = leidenalg.find_partition(
            graph,
            leidenalg.RBConfigurationVertexPartition,
            weights="weight",
            resolution_parameter=resolution,
            n_iterations=-1,
            seed=run_seed,
        )
        membership = [int(value) for value in partition.membership]
        modularity = float(partition.modularity)
        modularities.append(round(modularity, 6))
        cluster_counts.append(len(set(membership)))
        unique.add(frozenset(frozenset(i for i, c in enumerate(membership) if c == label)
                             for label in set(membership)))
        if best_membership is None or modularity > best_modularity:
            best_membership, best_modularity, best_seed = membership, modularity, run_seed
    return {
        "membership": best_membership,
        "n_clusters": len(set(best_membership)),
        "modularity": round(float(best_modularity), 6),
        "seed": best_seed,
        "n_runs": n_runs,
        "resolution": resolution,
        "modularities": modularities,
        "n_clusters_per_run": cluster_counts,
        "unique_partitions": len(unique),
    }


def louvain_clusters(graph: ig.Graph, resolution: float = 1.0, seed: int = 0) -> dict:
    """Run Louvain (`python-louvain`) and score it with the same modularity."""
    _validate_weighted_graph(graph)
    resolution = float(resolution)
    if not math.isfinite(resolution) or resolution <= 0:
        raise ValueError(f"resolution must be positive, got {resolution}")
    network = nx.Graph()
    network.add_nodes_from(range(graph.vcount()))
    for edge in graph.es:
        source, target = edge.source, edge.target
        network.add_edge(source, target, weight=float(edge["weight"]))
    partition = community_louvain.best_partition(
        network, weight="weight", resolution=resolution, random_state=int(seed)
    )
    membership = [int(partition[index]) for index in range(graph.vcount())]
    reference = leidenalg.RBConfigurationVertexPartition(
        graph,
        initial_membership=membership,
        weights="weight",
        resolution_parameter=resolution,
    )
    return {
        "membership": membership,
        "n_clusters": len(set(membership)),
        "modularity": round(float(reference.modularity), 6),
        "seed": int(seed),
    }


def relabel_clusters(membership: list[int], node_ids: list[str]) -> list[int]:
    """Number clusters 0..K-1 by size (largest first), then by smallest UniProt ID."""
    if len(membership) != len(node_ids):
        raise ValueError("membership and node_ids have different sizes")
    groups: dict[int, list[int]] = {}
    for index, label in enumerate(membership):
        groups.setdefault(int(label), []).append(index)
    order = sorted(
        groups.values(),
        key=lambda members: (-len(members), min(_normalize_uid(node_ids[i]) for i in members)),
    )
    mapping = {int(membership[members[0]]): new_id for new_id, members in enumerate(order)}
    return [mapping[int(label)] for label in membership]


def cluster_density(cluster_uids: set[str], edge_weights: pd.DataFrame) -> float:
    """Unweighted density 2E / (n(n-1)); 0 for clusters with fewer than 2 nodes."""
    nodes = {_normalize_uid(uid) for uid in cluster_uids}
    n = len(nodes)
    if n < 2:
        return 0.0
    internal = 0
    for protein_a, protein_b in zip(edge_weights["protein_a"], edge_weights["protein_b"]):
        if _normalize_uid(protein_a) in nodes and _normalize_uid(protein_b) in nodes:
            internal += 1
    return float(2 * internal / (n * (n - 1)))


def top_go_terms(cluster_uids: list[str], labels_by_uid: dict[str, set[str]], top_n: int = 3) -> str:
    """Most frequent positive GO terms of a cluster, from true labels only."""
    if top_n < 1:
        raise ValueError(f"top_n must be at least 1, got {top_n}")
    counts: Counter[str] = Counter()
    for uid in cluster_uids:
        counts.update(labels_by_uid.get(_normalize_uid(uid), set()))
    ranked = sorted(counts.items(), key=lambda item: (-item[1], item[0]))[:top_n]
    return "; ".join(f"{term} ({count})" for term, count in ranked)


def average_degree(edge_weights: pd.DataFrame, node_ids: list[str]) -> float:
    """Mean undirected degree over all nodes (isolated nodes count as degree 0)."""
    if not node_ids:
        return 0.0
    degree = Counter()
    for protein_a, protein_b in zip(edge_weights["protein_a"], edge_weights["protein_b"]):
        degree[_normalize_uid(protein_a)] += 1
        degree[_normalize_uid(protein_b)] += 1
    return float(sum(degree.get(_normalize_uid(uid), 0) for uid in node_ids) / len(node_ids))


def detect_abnormal(
    cluster_stats: pd.DataFrame,
    clusters: pd.DataFrame,
    disease_ids_by_gene: dict[str, set[str]],
    min_size: int = ABNORMAL_MIN_SIZE,
    min_disease_ratio: float = ABNORMAL_MIN_DISEASE_RATIO,
    min_disease_for_low_density: int = ABNORMAL_LOW_DENSITY_MIN_DISEASE_GENES,
    min_shared_disease_genes: int = ABNORMAL_SHARED_DISEASE_MIN_GENES,
) -> tuple[pd.DataFrame, float]:
    """Apply the three abnormal-cluster rules and return (stats, density_p10).

    Rule 1: size >= min_size and disease_ratio >= min_disease_ratio.
    Rule 2: density below the 10th percentile of clusters with size >= 2 and at
            least min_disease_for_low_density disease genes.
    Rule 3: at least min_shared_disease_genes cluster proteins share one disease ID.
    """
    if min_size < 1 or min_disease_for_low_density < 1 or min_shared_disease_genes < 1:
        raise ValueError("abnormal thresholds must be at least 1")
    if not 0.0 <= min_disease_ratio <= 1.0:
        raise ValueError(f"min_disease_ratio must be in [0, 1], got {min_disease_ratio}")
    frame = cluster_stats.copy()
    if list(frame.columns) != STATS_COLUMNS:
        raise ValueError(f"cluster_stats must have columns {STATS_COLUMNS}, got {list(frame.columns)}")
    non_singleton = frame.loc[frame["size"] >= 2, "density"]
    density_p10 = float(np.percentile(non_singleton.to_numpy(), 10)) if len(non_singleton) else 0.0

    cluster_genes: dict[int, set[str]] = {}
    for cluster_id, gene_name in zip(clusters["cluster_id"], clusters["gene_name"]):
        gene = str(gene_name).strip().upper()
        if gene:
            cluster_genes.setdefault(int(cluster_id), set()).add(gene)

    is_abnormal = []
    reasons = []
    for row in frame.itertuples(index=False):
        cluster_id = int(row.cluster_id)
        reason_list = []
        if int(row.size) >= min_size and float(row.disease_ratio) >= min_disease_ratio:
            reason_list.append(
                f"size={int(row.size)}>={min_size} và disease_ratio={float(row.disease_ratio):.2f}>={min_disease_ratio}"
            )
        if (
            int(row.size) >= 2
            and float(row.density) < density_p10
            and int(row.n_disease_genes) >= min_disease_for_low_density
        ):
            reason_list.append(
                f"density={float(row.density):.4f}<p10={density_p10:.4f} và n_disease_genes={int(row.n_disease_genes)}>={min_disease_for_low_density}"
            )
        disease_counts: Counter[str] = Counter()
        for gene in cluster_genes.get(cluster_id, set()):
            for disease_id in disease_ids_by_gene.get(gene, set()):
                disease_counts[disease_id] += 1
        if disease_counts:
            disease_id, count = max(disease_counts.items(), key=lambda item: (item[1], item[0]))
            if count >= min_shared_disease_genes:
                reason_list.append(f"{count} gene bệnh cùng bệnh {disease_id}")
        is_abnormal.append(bool(reason_list))
        reasons.append("; ".join(reason_list))
    frame["is_abnormal"] = pd.Series(is_abnormal, dtype=bool)
    frame["reason"] = reasons
    return frame[STATS_COLUMNS], density_p10


def build_cluster_tables(
    node_index: pd.DataFrame,
    gene_names: dict[str, str],
    edge_weights: pd.DataFrame,
    membership: list[int],
    labels_by_uid: dict[str, set[str]],
    disease_genes: dict[str, bool],
    disease_ids_by_gene: dict[str, set[str]],
    top_n_terms: int = 3,
) -> tuple[pd.DataFrame, pd.DataFrame, float]:
    """Build `clusters` and `cluster_stats` for every node in the export."""
    node_ids = [_normalize_uid(value) for value in node_index["uniprot_id"]]
    if len(node_ids) != len(membership):
        raise ValueError("membership does not match the node count")
    if len(set(node_ids)) != len(node_ids):
        raise ValueError("node_index has duplicate uniprot_id values")
    node_set = set(node_ids)
    for column in ("protein_a", "protein_b"):
        for uid in edge_weights[column]:
            if _normalize_uid(uid) not in node_set:
                raise ValueError(f"edge endpoint {uid!r} is not in node_index")

    cluster_ids = relabel_clusters(membership, node_ids)
    degree = Counter()
    for protein_a, protein_b in zip(edge_weights["protein_a"], edge_weights["protein_b"]):
        degree[_normalize_uid(protein_a)] += 1
        degree[_normalize_uid(protein_b)] += 1
    cluster_size = Counter(cluster_ids)
    members: dict[int, list[str]] = {}
    for uid, cluster_id in zip(node_ids, cluster_ids):
        members.setdefault(cluster_id, []).append(uid)

    cluster_rows = []
    for uid, cluster_id in zip(node_ids, cluster_ids):
        gene_name = str(gene_names.get(uid, "") or "").strip()
        normalized_gene = gene_name.upper()
        cluster_rows.append(
            {
                "cluster_id": int(cluster_id),
                "uniprot_id": uid,
                "gene_name": gene_name,
                "size_cluster": int(cluster_size[cluster_id]),
                "degree": int(degree.get(uid, 0)),
                "has_disease_gene": bool(disease_genes.get(normalized_gene, False)),
            }
        )
    clusters = pd.DataFrame(cluster_rows, columns=CLUSTER_COLUMNS)
    clusters = clusters.sort_values(["cluster_id", "uniprot_id"]).reset_index(drop=True)

    stats_rows = []
    for cluster_id in sorted(members):
        uids = sorted(members[cluster_id])
        size = len(uids)
        density = cluster_density(set(uids), edge_weights)
        disease_rows = clusters.loc[
            (clusters["cluster_id"] == cluster_id) & clusters["has_disease_gene"]
        ]
        n_disease = int(len(disease_rows))
        stats_rows.append(
            {
                "cluster_id": int(cluster_id),
                "size": int(size),
                "density": float(density),
                "n_disease_genes": n_disease,
                "disease_ratio": float(n_disease / size) if size else 0.0,
                "top_go_terms": top_go_terms(uids, labels_by_uid, top_n=top_n_terms),
                "is_abnormal": False,
                "reason": "",
            }
        )
    stats = pd.DataFrame(stats_rows, columns=STATS_COLUMNS)
    stats, density_p10 = detect_abnormal(stats, clusters, disease_ids_by_gene)
    return clusters, stats, density_p10


def _run_comparison(
    node_ids: list[str],
    x: torch.Tensor,
    edge_index: torch.Tensor,
    edge_attr: torch.Tensor,
    node_index: pd.DataFrame,
    alphas: tuple[float, ...],
    resolution: float,
    seed: int,
    n_runs: int,
    min_cluster_size: int,
) -> list[dict]:
    rows = []
    for alpha in alphas:
        weights = compute_edge_weights(x, edge_index, edge_attr, node_index, alpha)
        graph = build_graph(node_ids, weights)
        leiden = leiden_clusters(graph, resolution=resolution, seed=seed, n_runs=n_runs)
        louvain = louvain_clusters(graph, resolution=resolution, seed=seed)
        for method, result, runs in (
            ("leiden", leiden, n_runs),
            ("louvain", louvain, 1),
        ):
            sizes = Counter(result["membership"]).values()
            rows.append(
                {
                    "method": method,
                    "alpha": float(alpha),
                    "resolution": float(resolution),
                    "n_runs": int(runs),
                    "seed": int(seed),
                    "n_clusters": int(result["n_clusters"]),
                    "largest_cluster": int(max(sizes)),
                    "n_small_clusters": int(sum(1 for size in sizes if size < min_cluster_size)),
                    "modularity": float(result["modularity"]),
                }
            )
    return rows


def _write_comparison(rows: list[dict], out_csv: Path, out_md: Path) -> None:
    frame = pd.DataFrame(rows, columns=COMPARISON_COLUMNS)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(out_csv, index=False)
    columns = ["method", "alpha", "resolution", "n_runs", "n_clusters", "largest_cluster", "n_small_clusters", "modularity"]
    lines = [
        "| " + " | ".join(columns) + " |",
        "| " + " | ".join("---" for _ in columns) + " |",
    ]
    for row in frame[columns].itertuples(index=False):
        values = [
            f"{value:.4f}" if isinstance(value, float) and column != "alpha" else str(value)
            for column, value in zip(columns, row)
        ]
        lines.append("| " + " | ".join(values) + " |")
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


def save_size_distribution_plot(stats: pd.DataFrame, path: Path) -> None:
    """Save a PNG bar chart of cluster-size counts (docs/cluster_size_distribution.png)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sizes = stats["size"].astype(int)
    counts = sizes.value_counts().sort_index()
    width = max(6.0, min(12.0, 0.22 * len(counts) + 4.0))
    figure, axis = plt.subplots(figsize=(width, 4.5))
    axis.bar(counts.index.to_list(), counts.values.tolist(), color="#3b6ea5")
    axis.set_xlabel("Cluster size (number of proteins)")
    axis.set_ylabel("Number of clusters")
    axis.set_title(f"Leiden cluster size distribution ({len(stats)} clusters, {int(sizes.sum())} proteins)")
    axis.set_yscale("log")
    axis.grid(axis="y", alpha=0.3)
    for x_value, y_value in zip(counts.index, counts.values):
        axis.text(float(x_value), float(y_value) * 1.1, str(int(y_value)), ha="center", va="bottom", fontsize=8)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.tight_layout()
    figure.savefig(path, dpi=140)
    plt.close(figure)


def write_abnormal_csv(stats: pd.DataFrame, clusters: pd.DataFrame, path: Path) -> None:
    """Write abnormal clusters with their proteins and disease genes."""
    abnormal = stats[stats["is_abnormal"]].copy()
    rows = []
    for row in abnormal.itertuples(index=False):
        members = clusters[clusters["cluster_id"] == row.cluster_id]
        disease = members[members["has_disease_gene"]]
        rows.append(
            {
                "cluster_id": int(row.cluster_id),
                "size": int(row.size),
                "density": float(row.density),
                "n_disease_genes": int(row.n_disease_genes),
                "disease_ratio": float(row.disease_ratio),
                "top_go_terms": row.top_go_terms,
                "reason": row.reason,
                "genes": ";".join(
                    f"{g or u} ({u})" for u, g in zip(members["uniprot_id"], members["gene_name"])
                ),
                "disease_genes": ";".join(
                    f"{g or u} ({u})" for u, g in zip(disease["uniprot_id"], disease["gene_name"])
                ),
            }
        )
    columns = [
        "cluster_id",
        "size",
        "density",
        "n_disease_genes",
        "disease_ratio",
        "top_go_terms",
        "reason",
        "genes",
        "disease_genes",
    ]
    frame = pd.DataFrame(rows, columns=columns)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False)


def run_pipeline(
    graph_root: Path,
    version: str = "v1.0-demo100",
    namespace: str = "MF",
    alpha: float = 0.5,
    resolution: float = 1.0,
    seed: int = 0,
    n_runs: int = 10,
    alphas: tuple[float, ...] = DEFAULT_ALPHAS,
    min_cluster_size: int = MIN_CLUSTER_SIZE,
    proteins_path: Path | None = None,
    labels_path: Path | None = None,
    disease_path: Path | None = None,
    mim2gene_path: Path | None = None,
    output_dir: Path | None = None,
    results_dir: Path | None = None,
    docs_dir: Path | None = None,
    make_plot: bool = True,
) -> dict:
    """Run the full PPD-17 pipeline for one graph export and write all outputs."""
    from .disease import (
        disease_flags,
        disease_ids_by_gene,
        load_disease_links,
        normalize_gene_name,
    )

    repo_root = Path(__file__).resolve().parents[1]
    data_dir = repo_root / "ingestion" / "data"
    proteins_path = Path(proteins_path or data_dir / "interim" / "proteins")
    labels_path = Path(
        labels_path or data_dir / "processed" / "splits" / "go_annotations_filtered.parquet"
    )
    disease_path = Path(disease_path or data_dir / "interim" / "disease" / "en_product6.xml")
    mim2gene_path = Path(mim2gene_path or data_dir / "interim" / "disease" / "mim2gene.txt")
    output_dir = Path(output_dir or data_dir / "processed" / "clusters")
    results_dir = Path(results_dir or repo_root / "results")
    docs_dir = Path(docs_dir or repo_root / "docs")

    namespace = str(namespace).upper()
    if int(min_cluster_size) < 1:
        raise ValueError(f"min_cluster_size must be at least 1, got {min_cluster_size}")
    x, edge_index, edge_attr, node_index, _meta = load_export(graph_root, version, namespace)
    node_ids = [_normalize_uid(value) for value in node_index["uniprot_id"]]
    gene_names = load_gene_names(proteins_path)
    labels_by_uid = load_positive_labels(labels_path, namespace=namespace)
    links, disease_stats = load_disease_links(disease_path, mim2gene_path)
    disease_genes = disease_flags([gene_names.get(uid, "") for uid in node_ids], links)
    disease_ids = disease_ids_by_gene(links)

    edge_weights = compute_edge_weights(x, edge_index, edge_attr, node_index, alpha=alpha)
    graph = build_graph(node_ids, edge_weights)
    leiden = leiden_clusters(graph, resolution=resolution, seed=seed, n_runs=n_runs)
    louvain = louvain_clusters(graph, resolution=resolution, seed=seed)
    clusters, stats, density_p10 = build_cluster_tables(
        node_index,
        gene_names,
        edge_weights,
        leiden["membership"],
        labels_by_uid,
        disease_genes,
        disease_ids,
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    edge_weights.to_parquet(output_dir / "edge_weight.parquet", index=False)
    clusters.to_parquet(output_dir / "clusters.parquet", index=False)
    stats.to_parquet(output_dir / "cluster_stats.parquet", index=False)
    write_abnormal_csv(stats, clusters, output_dir / "abnormal_clusters.csv")

    sweep_rows = _run_comparison(
        node_ids,
        x,
        edge_index,
        edge_attr,
        node_index,
        tuple(float(value) for value in alphas),
        resolution,
        seed,
        n_runs,
        min_cluster_size,
    )
    _write_comparison(
        sweep_rows,
        results_dir / "leiden_comparison.csv",
        results_dir / "leiden_comparison.md",
    )

    plot_path = docs_dir / "cluster_size_distribution.png"
    if make_plot:
        save_size_distribution_plot(stats, plot_path)

    louvain_membership = relabel_clusters(louvain["membership"], node_ids)
    louvain_sizes = Counter(louvain_membership).values()
    metadata = {
        "version": version,
        "namespace": namespace,
        "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "graph": {
            "node_count": len(node_ids),
            "undirected_edge_count": len(edge_weights),
            "isolated_node_count": int(sum(1 for degree in clusters["degree"] if degree == 0)),
            "average_degree": round(average_degree(edge_weights, node_ids), 4),
        },
        "weighting": {
            "alpha": float(alpha),
            "formula": "weight = alpha * ((cosine + 1) / 2) + (1 - alpha) * score_norm",
            "score_norm": "edge_attr from PPD-15: (STRING score - 700) / 299",
            "alphas_tested": [float(value) for value in alphas],
            "cosine_min": round(float(edge_weights["cosine"].min()), 6) if len(edge_weights) else None,
            "cosine_max": round(float(edge_weights["cosine"].max()), 6) if len(edge_weights) else None,
            "weight_min": round(float(edge_weights["weight"].min()), 6) if len(edge_weights) else None,
            "weight_max": round(float(edge_weights["weight"].max()), 6) if len(edge_weights) else None,
        },
        "leiden": {
            "partition": "RBConfigurationVertexPartition",
            "resolution": float(resolution),
            "seed": int(seed),
            "best_seed": leiden["seed"],
            "n_runs": int(n_runs),
            "n_iterations": -1,
            "modularity": leiden["modularity"],
            "run_modularities": leiden["modularities"],
            "n_clusters_per_run": leiden["n_clusters_per_run"],
            "unique_partitions": leiden["unique_partitions"],
            "n_clusters": int(len(stats)),
            "n_non_singleton_clusters": int((stats["size"] >= 2).sum()),
            "n_small_clusters": int((stats["size"] < min_cluster_size).sum()),
            "min_cluster_size": int(min_cluster_size),
            "n_abnormal_clusters": int(stats["is_abnormal"].sum()),
            "density_p10": round(density_p10, 6),
        },
        "louvain": {
            "resolution": float(resolution),
            "seed": int(seed),
            "n_clusters": int(len(set(louvain_membership))),
            "largest_cluster": int(max(louvain_sizes)),
            "n_small_clusters": int(sum(1 for size in louvain_sizes if size < min_cluster_size)),
            "modularity": louvain["modularity"],
        },
        "disease": disease_stats,
        "criteria": {
            "abnormal_rule_1": f"size >= {ABNORMAL_MIN_SIZE} and disease_ratio >= {ABNORMAL_MIN_DISEASE_RATIO}",
            "abnormal_rule_2": (
                f"size >= 2 and density < p10(non-singleton clusters) and "
                f"n_disease_genes >= {ABNORMAL_LOW_DENSITY_MIN_DISEASE_GENES}"
            ),
            "abnormal_rule_3": (
                f">= {ABNORMAL_SHARED_DISEASE_MIN_GENES} disease genes share one disease ID"
            ),
            "small_cluster_rule": f"size < {int(min_cluster_size)} reported separately, never abnormal",
        },
        "files": {
            "clusters": str(output_dir / "clusters.parquet"),
            "cluster_stats": str(output_dir / "cluster_stats.parquet"),
            "edge_weight": str(output_dir / "edge_weight.parquet"),
            "abnormal_clusters": str(output_dir / "abnormal_clusters.csv"),
            "comparison_csv": str(results_dir / "leiden_comparison.csv"),
            "comparison_md": str(results_dir / "leiden_comparison.md"),
            "size_plot": str(plot_path) if make_plot else None,
        },
    }
    (output_dir / "metadata.json").write_text(
        json.dumps(metadata, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return {
        "metadata": metadata,
        "clusters": clusters,
        "cluster_stats": stats,
        "edge_weights": edge_weights,
        "comparison": sweep_rows,
    }

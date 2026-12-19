"""Sequence (ESM-2) and PPI (node2vec) features for the PPD-19 ablation."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch

ESM2_MODEL = "facebook/esm2_t6_8M_UR50D"

NODE2VEC_DEFAULTS = {
    "dim": 128,
    "walk_length": 20,
    "walks_per_node": 10,
    "window": 5,
    "negatives": 5,
    "epochs": 10,
    "lr": 0.01,
    "batch_size": 1024,
    "seed": 0,
}


def mean_pool_residues(
    hidden: torch.Tensor,
    input_ids: torch.Tensor,
    attention_mask: torch.Tensor,
    special_ids: list[int],
) -> torch.Tensor:
    """Mean of residue token states; pad, cls and eos tokens are excluded."""

    if hidden.ndim != 3:
        raise ValueError(f"hidden must have shape [batch, length, dim], got {tuple(hidden.shape)}")
    keep = attention_mask.bool().clone()
    for special in special_ids:
        keep &= input_ids.ne(int(special))
    weights = keep.unsqueeze(-1).to(hidden.dtype)
    summed = (hidden * weights).sum(dim=1)
    counts = weights.sum(dim=1).clamp(min=1)
    return summed / counts


def _esm2_limit(model, tokenizer) -> int:
    limit = int(model.config.max_position_embeddings)
    tok_limit = int(getattr(tokenizer, "model_max_length", limit))
    if 0 < tok_limit < 10**6:
        limit = min(limit, tok_limit)
    return limit - 2


def compute_esm2_embeddings(
    sequences: pd.DataFrame,
    output_path: Path,
    model_name: str = ESM2_MODEL,
    batch_size: int = 8,
) -> dict:
    """Mean-pooled ESM-2 embedding of each protein sequence (sorted by UniProt ID)."""

    import transformers
    from transformers import AutoModel, AutoTokenizer

    for column in ("uniprot_id", "sequence"):
        if column not in sequences.columns:
            raise ValueError(f"sequences have no '{column}' column")
    frame = sequences[["uniprot_id", "sequence"]].copy()
    frame["uniprot_id"] = frame["uniprot_id"].astype(str)
    if frame["uniprot_id"].duplicated().any():
        raise ValueError("sequences have duplicate uniprot_id values")
    if frame.empty:
        raise ValueError("sequences table is empty")
    frame = frame.sort_values("uniprot_id").reset_index(drop=True)
    if frame["sequence"].isna().any():
        raise ValueError("sequences have missing values")
    ids = list(frame["uniprot_id"])
    texts = ["".join(str(value).split()).upper() for value in frame["sequence"]]
    if any(not text for text in texts):
        raise ValueError("sequences contain an empty sequence")

    tokenizer = AutoTokenizer.from_pretrained(model_name)
    model = AutoModel.from_pretrained(model_name)
    model.eval()
    max_residues = _esm2_limit(model, tokenizer)
    if max_residues < 1:
        raise ValueError(f"model {model_name} has no room for residues")
    special_ids = [
        int(value)
        for value in {
            tokenizer.cls_token_id,
            tokenizer.eos_token_id,
            tokenizer.pad_token_id,
        }
        if value is not None
    ]

    chunks: list[tuple[int, str, int]] = []
    for index, text in enumerate(texts):
        for start in range(0, len(text), max_residues):
            piece = text[start : start + max_residues]
            chunks.append((index, piece, len(piece)))

    sums = None
    weights = np.zeros(len(ids), dtype=np.float64)
    for start in range(0, len(chunks), batch_size):
        batch = chunks[start : start + batch_size]
        encoded = tokenizer([piece for _, piece, _ in batch], return_tensors="pt", padding=True)
        with torch.no_grad():
            hidden = model(**encoded).last_hidden_state
        pooled = mean_pool_residues(
            hidden, encoded["input_ids"], encoded["attention_mask"], special_ids
        )
        if sums is None:
            sums = np.zeros((len(ids), pooled.shape[1]), dtype=np.float64)
        for (index, _, n_residues), vector in zip(batch, pooled.numpy()):
            sums[index] += vector.astype(np.float64) * n_residues
            weights[index] += n_residues

    matrix = (sums / weights[:, None]).astype(np.float32)
    if not np.isfinite(matrix).all():
        raise ValueError("ESM-2 embedding has non-finite values")

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    table = pd.DataFrame(
        {
            "uniprot_id": ids,
            "embedding": [row.tolist() for row in matrix],
            "model_name": model_name,
        }
    )
    table.to_parquet(output_path, index=False)
    summary = {
        "model_name": model_name,
        "model_version": f"{model_name}@{transformers.__version__}",
        "dim": int(matrix.shape[1]),
        "pooling": "mean_residues",
        "max_residues_per_chunk": int(max_residues),
        "n_proteins": len(ids),
        "n_chunks": len(chunks),
    }
    meta_path = output_path.parent / "meta.json"
    meta_path.write_text(json.dumps(summary, indent=2, sort_keys=True), encoding="utf-8")
    return summary


def load_embedding_table(path: Path) -> tuple[list[str], np.ndarray]:
    """Read ``uniprot_id, embedding`` Parquet and return IDs sorted with their matrix."""

    frame = pd.read_parquet(path)
    for column in ("uniprot_id", "embedding"):
        if column not in frame.columns:
            raise ValueError(f"embedding file {path} has no '{column}' column")
    frame["uniprot_id"] = frame["uniprot_id"].astype(str)
    if frame["uniprot_id"].duplicated().any():
        raise ValueError(f"embedding file {path} has duplicate uniprot_id values")
    if frame.empty:
        raise ValueError(f"embedding file {path} is empty")
    frame = frame.sort_values("uniprot_id").reset_index(drop=True)
    matrix = np.stack(
        [np.asarray(vector, dtype=np.float32).ravel() for vector in frame["embedding"]]
    )
    if not np.isfinite(matrix).all():
        raise ValueError(f"embedding file {path} has non-finite values")
    return [str(value) for value in frame["uniprot_id"]], matrix


def _save_embedding_table(
    ids: list[str], matrix: np.ndarray, output_path: Path, model_name: str
) -> None:
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        {
            "uniprot_id": [str(value) for value in ids],
            "embedding": [row.tolist() for row in matrix],
            "model_name": model_name,
        }
    ).to_parquet(output_path, index=False)


def adjacency(edge_index: torch.Tensor, num_nodes: int) -> list[list[int]]:
    """Undirected neighbour lists without self-loops; edges are made symmetric."""

    neighbours: list[set[int]] = [set() for _ in range(num_nodes)]
    if edge_index.numel():
        for src, dst in edge_index.t().tolist():
            src, dst = int(src), int(dst)
            if src == dst:
                continue
            if not (0 <= src < num_nodes and 0 <= dst < num_nodes):
                raise ValueError("edge_index has an out-of-range node index")
            neighbours[src].add(dst)
            neighbours[dst].add(src)
    return [sorted(item) for item in neighbours]


def random_walks(
    edge_index: torch.Tensor,
    num_nodes: int,
    walk_length: int,
    walks_per_node: int,
    seed: int = 0,
) -> list[list[int]]:
    """Uniform random walks from every node with degree > 0 (p = q = 1)."""

    if num_nodes < 1:
        raise ValueError("num_nodes must be at least 1")
    if walk_length < 1:
        raise ValueError(f"walk_length must be at least 1, got {walk_length}")
    if walks_per_node < 1:
        raise ValueError(f"walks_per_node must be at least 1, got {walks_per_node}")
    graph = adjacency(edge_index, num_nodes)
    rng = np.random.default_rng(seed)
    walks: list[list[int]] = []
    for node in range(num_nodes):
        if not graph[node]:
            continue
        for _ in range(walks_per_node):
            walk = [node]
            for _ in range(walk_length - 1):
                step = graph[walk[-1]]
                walk.append(step[int(rng.integers(len(step)))])
            walks.append(walk)
    return walks


def skipgram_pairs(walks: list[list[int]], window: int) -> list[tuple[int, int]]:
    """All (center, context) pairs in the window, without self-pairs."""

    if window < 1:
        raise ValueError(f"window must be at least 1, got {window}")
    pairs: list[tuple[int, int]] = []
    for walk in walks:
        for center_index, center in enumerate(walk):
            start = max(0, center_index - window)
            stop = min(len(walk), center_index + window + 1)
            for context_index in range(start, stop):
                context = walk[context_index]
                if context_index != center_index and context != center:
                    pairs.append((int(center), int(context)))
    return pairs


def train_node2vec(
    walks: list[list[int]],
    num_nodes: int,
    dim: int,
    window: int,
    negatives: int,
    epochs: int,
    lr: float,
    batch_size: int,
    seed: int = 0,
) -> np.ndarray:
    """Skip-gram with negative sampling; degree-0 nodes get a zero vector."""

    if dim < 1:
        raise ValueError(f"dim must be at least 1, got {dim}")
    if negatives < 1:
        raise ValueError(f"negatives must be at least 1, got {negatives}")
    if epochs < 1:
        raise ValueError(f"epochs must be at least 1, got {epochs}")
    if lr <= 0:
        raise ValueError(f"lr must be positive, got {lr}")
    if batch_size < 1:
        raise ValueError(f"batch_size must be at least 1, got {batch_size}")

    active = sorted({node for walk in walks for node in walk})
    if not active:
        return np.zeros((num_nodes, dim), dtype=np.float32)
    pairs = skipgram_pairs(walks, window)
    if not pairs:
        return np.zeros((num_nodes, dim), dtype=np.float32)

    torch.manual_seed(seed)
    generator = torch.Generator().manual_seed(seed)
    pair_tensor = torch.tensor(pairs, dtype=torch.long)
    active_tensor = torch.tensor(active, dtype=torch.long)

    in_embedding = torch.nn.Embedding(num_nodes, dim)
    out_embedding = torch.nn.Embedding(num_nodes, dim)
    torch.nn.init.normal_(in_embedding.weight, mean=0.0, std=0.1)
    torch.nn.init.normal_(out_embedding.weight, mean=0.0, std=0.1)
    optimizer = torch.optim.Adam(
        list(in_embedding.parameters()) + list(out_embedding.parameters()), lr=lr
    )

    for _ in range(epochs):
        order = torch.randperm(len(pair_tensor), generator=generator)
        for start in range(0, len(pair_tensor), batch_size):
            batch = pair_tensor[order[start : start + batch_size]]
            centers, contexts = batch[:, 0], batch[:, 1]
            negative_nodes = active_tensor[
                torch.randint(len(active_tensor), (len(batch), negatives), generator=generator)
            ]
            center_vectors = in_embedding(centers)
            positive = (center_vectors * out_embedding(contexts)).sum(dim=1)
            negative = torch.einsum("bd,bnd->bn", center_vectors, out_embedding(negative_nodes))
            loss = -torch.nn.functional.logsigmoid(positive).mean()
            loss = loss - torch.nn.functional.logsigmoid(-negative).mean()
            optimizer.zero_grad()
            loss.backward()
            optimizer.step()

    matrix = in_embedding.weight.detach().numpy().astype(np.float32).copy()
    degrees = np.zeros(num_nodes, dtype=np.int64)
    for walk in walks:
        for node in walk:
            degrees[node] += 1
    matrix[degrees == 0] = 0.0
    return matrix


def compute_node2vec_embeddings(
    export_dir: Path,
    output_path: Path,
    settings: dict | None = None,
) -> dict:
    """Run node2vec on the exported ``edge_index`` and save one row per node."""

    params = {**NODE2VEC_DEFAULTS, **(settings or {})}
    export_dir = Path(export_dir)
    data = torch.load(export_dir / "ppi_graph.pt", weights_only=False)
    node_index = pd.read_parquet(export_dir / "node_index.parquet")
    num_nodes = int(data.num_nodes)
    if len(node_index) != num_nodes:
        raise ValueError("node_index does not match the graph node count")
    walks = random_walks(
        data.edge_index,
        num_nodes,
        walk_length=int(params["walk_length"]),
        walks_per_node=int(params["walks_per_node"]),
        seed=int(params["seed"]),
    )
    matrix = train_node2vec(
        walks,
        num_nodes,
        dim=int(params["dim"]),
        window=int(params["window"]),
        negatives=int(params["negatives"]),
        epochs=int(params["epochs"]),
        lr=float(params["lr"]),
        batch_size=int(params["batch_size"]),
        seed=int(params["seed"]),
    )
    if not np.isfinite(matrix).all():
        raise ValueError("node2vec embedding has non-finite values")
    degrees = np.count_nonzero(matrix, axis=1)
    _save_embedding_table(
        [str(value) for value in node_index["uniprot_id"]],
        matrix,
        output_path,
        model_name="node2vec",
    )
    summary = {
        "model_name": "node2vec",
        "dim": int(matrix.shape[1]),
        "n_nodes": num_nodes,
        "n_isolated_zero": int((matrix == 0).all(axis=1).sum()),
        "n_nonzero_vectors": int((degrees > 0).sum()),
        "n_walks": len(walks),
        "n_pairs": len(skipgram_pairs(walks, int(params["window"]))),
        "params": params,
    }
    (Path(output_path).parent / "meta.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True), encoding="utf-8"
    )
    return summary

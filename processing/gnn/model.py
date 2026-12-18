"""GraphSAGE and GAT models for multi-label GO prediction (PPD-16)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import torch
from torch import nn
from torch.nn import functional as F
from torch_geometric.nn import GATConv, SAGEConv

MODEL_NAMES = ("graphsage", "gat")


def model_version(model_name: str) -> str:
    return f"gnn-{model_name}-0.1"


class GraphSAGE(nn.Module):
    """Two SAGEConv layers, output layer norm and a linear GO head."""

    def __init__(self, dim: int, hidden: int, n_terms: int, dropout: float):
        super().__init__()
        self.conv1 = SAGEConv(dim, hidden)
        self.conv2 = SAGEConv(hidden, hidden)
        self.norm = nn.LayerNorm(hidden)
        self.head = nn.Linear(hidden, n_terms)
        self.dropout = dropout

    def forward(self, x: torch.Tensor, edge_index: torch.Tensor) -> torch.Tensor:
        x = F.relu(self.conv1(x, edge_index))
        x = F.dropout(x, p=self.dropout, training=self.training)
        x = F.relu(self.conv2(x, edge_index))
        x = self.norm(x)
        x = F.dropout(x, p=self.dropout, training=self.training)
        return self.head(x)


class GAT(nn.Module):
    """Two multi-head GATConv layers, output layer norm and a linear GO head."""

    def __init__(
        self, dim: int, hidden: int, n_terms: int, dropout: float, heads: int = 4
    ):
        super().__init__()
        if heads < 1 or hidden % heads:
            raise ValueError(f"hidden {hidden} must be divisible by heads {heads}")
        per_head = hidden // heads
        self.conv1 = GATConv(dim, per_head, heads=heads, concat=True, dropout=dropout)
        self.conv2 = GATConv(hidden, per_head, heads=heads, concat=True, dropout=dropout)
        self.norm = nn.LayerNorm(hidden)
        self.head = nn.Linear(hidden, n_terms)
        self.dropout = dropout

    def forward(self, x: torch.Tensor, edge_index: torch.Tensor) -> torch.Tensor:
        x = F.elu(self.conv1(x, edge_index))
        x = F.dropout(x, p=self.dropout, training=self.training)
        x = F.elu(self.conv2(x, edge_index))
        x = self.norm(x)
        x = F.dropout(x, p=self.dropout, training=self.training)
        return self.head(x)


def build_model(
    model_name: str,
    dim: int,
    hidden: int,
    n_terms: int,
    dropout: float,
    heads: int = 4,
) -> nn.Module:
    model_name = model_name.lower()
    if model_name == "graphsage":
        return GraphSAGE(dim, hidden, n_terms, dropout)
    if model_name == "gat":
        return GAT(dim, hidden, n_terms, dropout, heads=heads)
    raise ValueError(f"unknown model {model_name!r}; expected one of {', '.join(MODEL_NAMES)}")


def predict_scores(model: nn.Module, x: torch.Tensor, edge_index: torch.Tensor) -> np.ndarray:
    """Sigmoid scores in [0, 1] for every node and GO term."""
    model.eval()
    with torch.no_grad():
        scores = torch.sigmoid(model(x, edge_index)).cpu().numpy().astype(np.float32)
    if not np.isfinite(scores).all() or (scores.size and (scores.min() < 0 or scores.max() > 1)):
        raise ValueError("model produced scores outside [0, 1] or not finite")
    return scores


def save_checkpoint(path: Path, model: nn.Module, meta: dict) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    torch.save({"state_dict": model.state_dict(), "meta": meta}, path)


def load_checkpoint(path: Path) -> tuple[nn.Module, dict]:
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"missing checkpoint {path}; run 'python -m gnn train' first")
    payload = torch.load(path, map_location="cpu", weights_only=True)
    meta = payload["meta"]
    model = build_model(
        meta["model"],
        int(meta["dim"]),
        int(meta["hidden"]),
        len(meta["terms"]),
        float(meta["dropout"]),
        heads=int(meta.get("heads", 4)),
    )
    model.load_state_dict(payload["state_dict"])
    model.eval()
    return model, meta

"""GoHead MLP and checkpoint helpers."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import torch
from torch import nn


class GoHead(nn.Module):
    """Small multi-label MLP on top of a frozen DeepFRI embedding."""

    def __init__(self, dim: int, hidden: int, n_terms: int, dropout: float):
        super().__init__()
        self.net = nn.Sequential(
            nn.Dropout(dropout),
            nn.Linear(dim, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, n_terms),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.net(x)


def predict_scores(model: GoHead, X: np.ndarray, batch_size: int = 256) -> np.ndarray:
    """Sigmoid scores in [0, 1] for every protein and GO term."""

    model.eval()
    outputs = []
    with torch.no_grad():
        for start in range(0, len(X), batch_size):
            batch = torch.from_numpy(np.asarray(X[start : start + batch_size], dtype=np.float32))
            outputs.append(torch.sigmoid(model(batch)).cpu().numpy())
    if not outputs:
        return np.zeros((0, 0), dtype=np.float32)
    return np.concatenate(outputs, axis=0)


def save_checkpoint(path: Path, model: GoHead, meta: dict) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    torch.save({"state_dict": model.state_dict(), "meta": meta}, path)


def load_checkpoint(path: Path) -> tuple[GoHead, dict]:
    payload = torch.load(Path(path), map_location="cpu", weights_only=False)
    meta = payload["meta"]
    model = GoHead(meta["dim"], meta["hidden"], len(meta["terms"]), meta["dropout"])
    model.load_state_dict(payload["state_dict"])
    model.eval()
    return model, meta

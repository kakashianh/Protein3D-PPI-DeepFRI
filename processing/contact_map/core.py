"""Compute Cα contact maps for one protein (PPD-8).

Two pure functions do all the work. :func:`contact_map` turns Cα coordinates
into an adjacency matrix, and :func:`edges_from_matrix` turns an adjacency
matrix into an edge table. Neither function reads a file or starts Spark, so
both are easy to test.

A residue pair is in contact when the distance between the two Cα atoms is at
most the threshold (default 10.0 Å).
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

DEFAULT_THRESHOLD = 10.0
DEFAULT_BLOCK_SIZE = 1024

EDGE_COLUMNS: tuple[str, ...] = ("i", "j")
EDGE_COLUMNS_WITH_DISTANCE: tuple[str, ...] = ("i", "j", "distance")


def as_coords(coords: Any) -> np.ndarray:
    """Return coordinates as a finite ``(L, 3)`` float64 array."""

    array = np.asarray(coords, dtype=np.float64)
    if array.size == 0:
        return array.reshape(0, 3)
    if array.ndim != 2 or array.shape[1] != 3:
        raise ValueError(f"coords must have shape (L, 3), got {array.shape}")
    if not np.isfinite(array).all():
        raise ValueError("coords contain NaN or infinite values")
    return array


def _check_block_size(block_size: int) -> int:
    if int(block_size) < 1:
        raise ValueError("block_size must be a positive integer")
    return int(block_size)


def _block_distances(
    array: np.ndarray, block_size: int, norms: np.ndarray | None = None
):
    """Yield ``(start, stop, distances)`` for blocks of rows.

    Distances are block rows x all rows, so the temporary arrays stay small
    even for long chains. The identity ``|a - b|^2 = |a|^2 + |b|^2 - 2ab``
    avoids a full ``(L, L, 3)`` difference array.
    """

    block_size = _check_block_size(block_size)
    if norms is None:
        norms = np.einsum("ij,ij->i", array, array)
    for start in range(0, len(array), block_size):
        stop = min(start + block_size, len(array))
        block = array[start:stop]
        squared = np.maximum(
            norms[start:stop][:, None] + norms[None, :] - 2.0 * (block @ array.T),
            0.0,
        )
        # A residue is at distance 0 from itself. The identity above can leave
        # a rounding error of about 1e-14 here, so write the diagonal exactly.
        squared[np.arange(stop - start), np.arange(start, stop)] = 0.0
        yield start, stop, np.sqrt(squared)


def distance_matrix(
    coords: Any, block_size: int = DEFAULT_BLOCK_SIZE
) -> np.ndarray:
    """Return the full Cα distance matrix in Å, shape ``(L, L)``."""

    array = as_coords(coords)
    out = np.zeros((len(array), len(array)), dtype=np.float64)
    for start, stop, distances in _block_distances(array, block_size):
        out[start:stop] = distances
    return out


def contact_map(
    coords: Any,
    threshold: float = DEFAULT_THRESHOLD,
    block_size: int = DEFAULT_BLOCK_SIZE,
) -> np.ndarray:
    """Return the residue contact map as ``(L, L)`` boolean.

    ``matrix[i, j]`` is True when the Cα of residue ``i`` and the Cα of
    residue ``j`` are at most ``threshold`` Å apart. The matrix is symmetric
    and the diagonal is True.
    """

    if not np.isfinite(threshold) or float(threshold) <= 0.0:
        raise ValueError("threshold must be a positive number of Å")

    array = as_coords(coords)
    out = np.zeros((len(array), len(array)), dtype=bool)
    for start, stop, distances in _block_distances(array, block_size):
        out[start:stop] = distances <= float(threshold)
    return out


def edges_from_matrix(
    matrix: Any, distances: Any | None = None
) -> pd.DataFrame:
    """Return the edges of an adjacency matrix as a table.

    A self loop is dropped and each undirected edge is written once, with
    ``i < j`` and ``i`` ascending. When ``distances`` is given, its ``[i, j]``
    values are added as a ``distance`` column in Å.
    """

    array = np.asarray(matrix)
    if array.ndim != 2 or array.shape[0] != array.shape[1]:
        raise ValueError(f"matrix must be square, got shape {array.shape}")

    rows, cols = np.nonzero(np.triu(np.asarray(array, dtype=bool), k=1))
    frame = pd.DataFrame(
        {
            "i": pd.Series(rows, dtype="int32"),
            "j": pd.Series(cols, dtype="int32"),
        }
    )

    if distances is None:
        return frame[list(EDGE_COLUMNS)]

    values = np.asarray(distances, dtype=np.float64)
    if values.shape != array.shape:
        raise ValueError(
            f"distances must have shape {array.shape}, got {values.shape}"
        )
    frame["distance"] = values[rows, cols]
    return frame[list(EDGE_COLUMNS_WITH_DISTANCE)]

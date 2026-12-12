"""PPD-8: Cα contact maps (residue graph edges) from the residue table."""

from .core import (
    DEFAULT_BLOCK_SIZE,
    DEFAULT_THRESHOLD,
    EDGE_COLUMNS,
    EDGE_COLUMNS_WITH_DISTANCE,
    as_coords,
    contact_map,
    distance_matrix,
    edges_from_matrix,
)

__all__ = [
    "DEFAULT_BLOCK_SIZE",
    "DEFAULT_THRESHOLD",
    "EDGE_COLUMNS",
    "EDGE_COLUMNS_WITH_DISTANCE",
    "as_coords",
    "contact_map",
    "distance_matrix",
    "edges_from_matrix",
]

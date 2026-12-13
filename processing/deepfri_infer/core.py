"""PPD-10: build DeepFRI inputs from the PPD-7/PPD-8 tables and post-process scores.

The helpers here do not import TensorFlow. The model code lives in
``deepfri_infer.predictor``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

DEFAULT_NAMESPACES = ("MF", "BP", "CC")
DEFAULT_CMAP_THRESHOLD = 10.0
DEFAULT_MAX_LENGTH = 1500
DEFAULT_TOP_K = 10

# Alphabet used by ``deepfrier.utils.seq2onehot``. Any other letter maps to X.
DEEPFRI_ALPHABET = "D G U L N T K H Y W C P V S O I E F X Q A B Z R M".split()

EMBEDDING_COLUMNS = [
    "uniprot_id",
    "model_name",
    "embedding",
    "structure_source",
    "length",
    "truncated",
    "split",
    "dataset_version",
    "inference_version",
]

PREDICTION_COLUMNS = [
    "uniprot_id",
    "namespace",
    "go_id",
    "go_name",
    "score",
    "model_name",
    "split",
    "dataset_version",
    "inference_version",
]

ERROR_COLUMNS = ["uniprot_id", "error_type", "message"]


def normalize_sequence(sequence: str) -> str:
    """Upper-case a sequence and map unknown letters to ``X``."""

    out = []
    for letter in str(sequence).strip().upper():
        out.append(letter if letter in DEEPFRI_ALPHABET else "X")
    return "".join(out)


def sequence_from_residues(frame) -> str:
    """Build the one-letter sequence in contact-map order.

    Residues without C-alpha are dropped: PPD-8 drops them too, so the
    sequence matches the matrix shape.
    """

    if frame.empty:
        return ""
    table = frame.sort_values("residue_index")
    if "is_missing_ca" in table.columns:
        table = table[~table["is_missing_ca"].astype(bool)]
    return normalize_sequence("".join(str(x) for x in table["residue_one_letter"]))


def load_contact_map(path: Path) -> np.ndarray:
    """Load a binary contact map written by PPD-8."""

    matrix = np.load(Path(path))
    matrix = np.asarray(matrix, dtype=np.float32)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError(f"contact map must be square, got shape {matrix.shape}")
    if matrix.size == 0:
        raise ValueError("contact map is empty")
    return matrix


def contact_adjacency(matrix: np.ndarray, threshold: float = DEFAULT_CMAP_THRESHOLD) -> np.ndarray:
    """Return a binary adjacency matrix with a self-loop on the diagonal.

    PPD-8 writes binary 0/1 maps. A float distance map is thresholded.
    """

    array = np.asarray(matrix, dtype=np.float32)
    if float(array.max()) > 1.0:
        adjacency = (array < threshold).astype(np.float32)
    else:
        adjacency = (array > 0).astype(np.float32)
    np.fill_diagonal(adjacency, 1.0)
    return adjacency


def crop_pair(sequence: str, matrix: np.ndarray, max_length: int) -> tuple[str, np.ndarray]:
    """Keep only the first ``max_length`` residues of a pair."""

    if max_length <= 0 or len(sequence) <= max_length:
        return sequence, matrix
    limit = min(max_length, matrix.shape[0])
    return sequence[:limit], matrix[:limit, :limit]


def check_pair(sequence: str, matrix: np.ndarray) -> dict:
    """Describe one input pair and flag shape problems."""

    length = len(sequence)
    size = int(matrix.shape[0])
    upper = np.triu(np.ones_like(matrix, dtype=bool), k=1)
    contacts = int(np.count_nonzero((matrix > 0) & upper))
    return {
        "sequence_length": length,
        "contact_map_size": size,
        "length_match": length == size,
        "contacts": contacts,
        "mean_degree": round(2.0 * contacts / size, 3) if size else 0.0,
        "diagonal_is_contact": bool(np.all(np.diag(matrix) > 0)),
    }


def l2_normalize(vector: np.ndarray) -> np.ndarray:
    """Return the vector as float32 with unit L2 norm."""

    array = np.asarray(vector, dtype=np.float32).reshape(-1)
    norm = float(np.linalg.norm(array))
    if norm == 0.0:
        return array
    return (array / norm).astype(np.float32)


def top_go_terms(
    scores: np.ndarray,
    goterms,
    gonames,
    k: int = DEFAULT_TOP_K,
    threshold: float = 0.0,
) -> list[dict]:
    """Return the ``k`` highest scoring GO terms."""

    values = np.asarray(scores, dtype=float).reshape(-1)
    order = np.argsort(values)[::-1][: max(k, 0)]
    terms = []
    for index in order:
        score = float(values[index])
        if score < threshold:
            continue
        terms.append(
            {
                "go_id": str(goterms[index]),
                "go_name": str(gonames[index]),
                "score": round(score, 6),
            }
        )
    return terms


def read_ids(path: Path) -> list[str]:
    """Read one UniProt ID per line, skipping a ``uniprot_id`` header."""

    ids = []
    with Path(path).open("r", encoding="utf-8") as handle:
        for line in handle:
            value = line.strip()
            if not value or value.lower() == "uniprot_id":
                continue
            ids.append(value.split(",")[0].strip())
    return ids

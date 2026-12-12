from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from contact_map.core import (
    DEFAULT_THRESHOLD,
    contact_map,
    distance_matrix,
    edges_from_matrix,
)


def chain(count: int, spacing: float = 3.8) -> np.ndarray:
    """Cα coordinates on a straight line, ``spacing`` Å apart."""

    return np.stack(
        [np.arange(count, dtype=float) * spacing, np.zeros(count), np.zeros(count)],
        axis=1,
    )


def test_default_threshold_is_ten_angstrom() -> None:
    assert DEFAULT_THRESHOLD == 10.0


def test_diagonal_is_true() -> None:
    matrix = contact_map(chain(5))
    assert matrix.dtype == bool
    assert matrix.shape == (5, 5)
    assert matrix.diagonal().all()


def test_matrix_is_symmetric() -> None:
    rng = np.random.default_rng(7)
    coords = rng.normal(scale=6.0, size=(30, 3))
    matrix = contact_map(coords)
    assert np.array_equal(matrix, matrix.T)
    assert matrix.any() and not matrix.all()


def test_threshold_9_9_has_edge_and_10_1_has_no_edge() -> None:
    close = np.array([[0.0, 0.0, 0.0], [9.9, 0.0, 0.0]])
    far = np.array([[0.0, 0.0, 0.0], [10.1, 0.0, 0.0]])
    assert contact_map(close)[0, 1]
    assert contact_map(close)[1, 0]
    assert not contact_map(far)[0, 1]
    assert not contact_map(far)[1, 0]


def test_pair_at_exact_threshold_is_a_contact() -> None:
    edge = np.array([[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]])
    assert contact_map(edge)[0, 1]


def test_custom_threshold_changes_edges() -> None:
    coords = np.array([[0.0, 0.0, 0.0], [7.0, 0.0, 0.0]])
    assert contact_map(coords)[0, 1]
    assert not contact_map(coords, threshold=5.0)[0, 1]


def test_distance_matrix_matches_brute_force() -> None:
    rng = np.random.default_rng(11)
    coords = rng.normal(scale=5.0, size=(20, 3))
    expected = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=-1)
    assert np.allclose(distance_matrix(coords), expected)
    assert np.allclose(np.diag(distance_matrix(coords)), 0.0)


def test_block_size_does_not_change_the_result() -> None:
    rng = np.random.default_rng(13)
    coords = rng.normal(scale=6.0, size=(25, 3))
    blocked = distance_matrix(coords, block_size=4)
    whole = distance_matrix(coords, block_size=1024)
    assert np.allclose(blocked, whole)
    assert np.array_equal(
        contact_map(coords, block_size=3), contact_map(coords, block_size=1024)
    )


def test_known_chain_contact_count() -> None:
    # 10 residues 3.8 Å apart: only neighbours one or two steps away are
    # within 10 Å, so 9 + 8 = 17 edges.
    matrix = contact_map(chain(10))
    edges = edges_from_matrix(matrix)
    assert len(edges) == 17
    assert (edges["j"] - edges["i"]).max() == 2


def test_edges_have_i_below_j_and_no_self_loop() -> None:
    rng = np.random.default_rng(17)
    coords = rng.normal(scale=6.0, size=(40, 3))
    edges = edges_from_matrix(contact_map(coords))
    assert list(edges.columns) == ["i", "j"]
    assert (edges["i"] < edges["j"]).all()
    assert not edges.duplicated().any()
    assert edges["i"].is_monotonic_increasing


def test_edges_count_matches_matrix() -> None:
    coords = chain(12)
    matrix = contact_map(coords)
    upper = int(np.triu(matrix, k=1).sum())
    assert len(edges_from_matrix(matrix)) == upper


def test_edges_carry_distance_when_given() -> None:
    coords = np.array([[0.0, 0.0, 0.0], [3.0, 4.0, 0.0], [30.0, 0.0, 0.0]])
    distances = distance_matrix(coords)
    edges = edges_from_matrix(contact_map(coords), distances)
    assert list(edges.columns) == ["i", "j", "distance"]
    assert len(edges) == 1
    assert edges.loc[0, "i"] == 0 and edges.loc[0, "j"] == 1
    assert edges.loc[0, "distance"] == pytest.approx(5.0)


def test_empty_input_gives_empty_output() -> None:
    matrix = contact_map(np.zeros((0, 3)))
    assert matrix.shape == (0, 0)
    edges = edges_from_matrix(matrix)
    assert edges.empty
    assert list(edges.columns) == ["i", "j"]


def test_bad_coords_are_rejected() -> None:
    with pytest.raises(ValueError):
        contact_map(np.zeros((4, 2)))
    with pytest.raises(ValueError):
        contact_map(np.array([[0.0, 0.0, np.nan]]))
    with pytest.raises(ValueError):
        distance_matrix(np.zeros((4, 2)))


def test_bad_threshold_and_block_size_are_rejected() -> None:
    coords = chain(3)
    with pytest.raises(ValueError):
        contact_map(coords, threshold=0.0)
    with pytest.raises(ValueError):
        contact_map(coords, threshold=-1.0)
    with pytest.raises(ValueError):
        distance_matrix(coords, block_size=0)


def test_bad_matrix_and_distances_are_rejected() -> None:
    with pytest.raises(ValueError):
        edges_from_matrix(np.zeros((3, 4)))
    with pytest.raises(ValueError):
        edges_from_matrix(np.eye(3), np.zeros((2, 2)))


def test_real_residue_table_if_present() -> None:
    path = (
        Path(__file__).resolve().parents[2]
        / "ingestion"
        / "data"
        / "processed"
        / "residues"
    )
    files = sorted(path.glob("**/*.parquet")) if path.is_dir() else []
    if not files:
        pytest.skip("no residue parquet table")

    frame = pd.concat([pd.read_parquet(file) for file in files], ignore_index=True)
    for uniprot_id, group in frame.groupby("uniprot_id"):
        residues = group.sort_values("residue_index")
        residues = residues[~residues["is_missing_ca"].fillna(False)]
        coords = residues[["ca_x", "ca_y", "ca_z"]].to_numpy()
        if len(coords) < 2:
            continue
        matrix = contact_map(coords)
        edges = edges_from_matrix(matrix, distance_matrix(coords))
        assert matrix.shape == (len(coords), len(coords))
        assert np.array_equal(matrix, matrix.T)
        assert matrix.diagonal().all()
        assert len(edges) > 0
        assert (edges["distance"] <= DEFAULT_THRESHOLD).all()
        assert (edges["distance"] > 0).all()

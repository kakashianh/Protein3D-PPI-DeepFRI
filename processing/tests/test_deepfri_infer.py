"""Tests for PPD-10 helpers. They do not need TensorFlow."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest

from deepfri_infer.core import (
    check_pair,
    contact_adjacency,
    crop_pair,
    l2_normalize,
    load_contact_map,
    normalize_sequence,
    sequence_from_residues,
    top_go_terms,
)
from deepfri_infer.job import JobSettings, load_splits, run, validate_inputs


def _residues(letters: str, missing: int | None = None) -> pd.DataFrame:
    rows = []
    for index, letter in enumerate(letters, start=1):
        rows.append(
            {
                "uniprot_id": "P1",
                "residue_index": index,
                "residue_one_letter": letter,
                "is_missing_ca": missing == index,
            }
        )
    return pd.DataFrame(rows)


def test_sequence_from_residues_follows_index_order_and_drops_missing_ca():
    frame = _residues("ACDE")
    frame = frame.sort_values("residue_index", ascending=False)
    assert sequence_from_residues(frame) == "ACDE"
    assert sequence_from_residues(_residues("ACDE", missing=2)) == "ADE"


def test_normalize_sequence_maps_unknown_letters_to_x():
    assert normalize_sequence("acde!z") == "ACDEXZ"


def test_contact_adjacency_keeps_binary_map_and_adds_self_loops():
    matrix = np.array([[1, 0], [0, 1]], dtype=np.float32)
    adjacency = contact_adjacency(matrix)
    assert adjacency.shape == (2, 2)
    assert adjacency.tolist() == [[1.0, 0.0], [0.0, 1.0]]


def test_contact_adjacency_thresholds_distance_map():
    matrix = np.array([[0.0, 5.0], [5.0, 0.0]], dtype=np.float32)
    assert contact_adjacency(matrix, threshold=10.0).tolist() == [[1.0, 1.0], [1.0, 1.0]]
    assert contact_adjacency(matrix, threshold=1.0).tolist() == [[1.0, 0.0], [0.0, 1.0]]


def test_load_contact_map_rejects_non_square(tmp_path):
    path = tmp_path / "bad.npy"
    np.save(path, np.zeros((3, 2), dtype=np.float32))
    with pytest.raises(ValueError, match="square"):
        load_contact_map(path)


def test_check_pair_counts_contacts_once():
    matrix = np.eye(4, dtype=np.float32)
    matrix[0, 3] = matrix[3, 0] = 1.0
    info = check_pair("ACDE", matrix)
    assert info["sequence_length"] == 4
    assert info["length_match"] is True
    assert info["contacts"] == 1
    assert info["diagonal_is_contact"] is True
    assert check_pair("ACD", matrix)["length_match"] is False


def test_crop_pair_keeps_matching_blocks():
    matrix = np.ones((5, 5), dtype=np.float32)
    sequence, cropped = crop_pair("ACDEF", matrix, 3)
    assert sequence == "ACD"
    assert cropped.shape == (3, 3)


def test_l2_normalize_gives_unit_norm_float32():
    vector = l2_normalize(np.array([3.0, 4.0]))
    assert vector.dtype == np.float32
    assert pytest.approx(float(np.linalg.norm(vector))) == 1.0


def test_top_go_terms_sorts_and_limits():
    goterms = ["GO:1", "GO:2", "GO:3"]
    gonames = ["a", "b", "c"]
    ranked = top_go_terms(np.array([0.2, 0.9, 0.5]), goterms, gonames, k=2)
    assert [item["go_id"] for item in ranked] == ["GO:2", "GO:3"]
    assert ranked[0]["score"] == 0.9


def _write_inputs(tmp_path, ids=("P1", "P2"), length=4):
    residues_dir = tmp_path / "residues" / "source=pdb"
    residues_dir.mkdir(parents=True)
    rows = []
    for uniprot_id in ids:
        for index, letter in enumerate("ACDE" * (length // 4 + 1), start=1):
            if index > length:
                break
            rows.append(
                {
                    "uniprot_id": uniprot_id,
                    "residue_index": index,
                    "residue_one_letter": letter,
                    "is_missing_ca": False,
                }
            )
    pd.DataFrame(rows).to_parquet(residues_dir / "part.parquet", index=False)
    maps_dir = tmp_path / "contact_maps"
    maps_dir.mkdir()
    for uniprot_id in ids:
        np.save(maps_dir / f"{uniprot_id}.npy", np.eye(length, dtype=np.float32))
        (tmp_path / "contact_maps").joinpath(f"{uniprot_id}.npy")
    splits = pd.DataFrame(
        {
            "uniprot_id": list(ids),
            "cluster_id": ["c1", "c2"],
            "split": ["train", "test"],
            "dataset_version": ["v1.0-demo100", "v1.0-demo100"],
            "seed": [0, 0],
        }
    )
    splits_path = tmp_path / "splits.parquet"
    splits.to_parquet(splits_path, index=False)
    ids_file = tmp_path / "ids.csv"
    ids_file.write_text("uniprot_id\n" + "\n".join(ids) + "\n", encoding="utf-8")
    return residues_dir.parent, maps_dir, splits_path, ids_file


def test_validate_inputs_reports_length_mismatch(tmp_path):
    _, maps_dir, _, _ = _write_inputs(tmp_path)
    sequences = {"P1": "ACDE", "P2": "ACDE"}
    np.save(maps_dir / "P2.npy", np.eye(3, dtype=np.float32))
    ready, errors = validate_inputs(sequences, maps_dir, max_length=1500)
    assert [item["uniprot_id"] for item in ready] == ["P1"]
    assert errors[0]["error_type"] == "length_mismatch"


def test_load_splits_filters_dataset_version(tmp_path):
    splits = pd.DataFrame(
        {
            "uniprot_id": ["P1", "P2"],
            "dataset_version": ["v1.0-demo100", "v0.9"],
            "split": ["train", "val"],
        }
    )
    path = tmp_path / "splits.parquet"
    splits.to_parquet(path, index=False)
    assert load_splits(path, "v1.0-demo100") == {"P1": "train"}


class _FakeModel:
    def __init__(self):
        self.goterms = ["GO:1", "GO:2"]
        self.gonames = ["one", "two"]
        self.model_name = "fake"

    def predict(self, sequence, matrix):
        return {
            "embedding": np.array([0.6, 0.8], dtype=np.float32),
            "embedding_dim": 2,
            "go_scores": {"GO:1": 0.1, "GO:2": 0.7},
            "model_name": "fake",
            "tensorflow_version": "test",
        }


def test_dry_run_writes_nothing(tmp_path):
    residues_parent, maps_dir, splits_path, ids_file = _write_inputs(tmp_path)
    settings = JobSettings(
        residues_dir=residues_parent,
        contact_maps_dir=maps_dir,
        splits_path=splits_path,
        id_file=ids_file,
        output=tmp_path / "out",
        dry_run=True,
        dataset_version="v1.0-demo100",
    )
    summary = run(settings)
    assert summary["proteins_ready"] == 2
    assert summary["split_sizes"] == {"train": 1, "test": 1}
    assert not (tmp_path / "out").exists()


def test_run_writes_embeddings_and_predictions(tmp_path):
    residues_parent, maps_dir, splits_path, ids_file = _write_inputs(tmp_path)
    settings = JobSettings(
        residues_dir=residues_parent,
        contact_maps_dir=maps_dir,
        splits_path=splits_path,
        id_file=ids_file,
        output=tmp_path / "out",
        namespaces=("MF",),
        top_k=1,
        dataset_version="v1.0-demo100",
        sample_output=tmp_path / "sample.json",
    )
    summary = run(settings, predictor_factory=lambda models_dir, namespace: _FakeModel())

    embeddings = pd.read_parquet(tmp_path / "out" / "embeddings.parquet")
    assert list(embeddings["uniprot_id"]) == ["P1", "P2"]
    assert embeddings["embedding"].map(len).tolist() == [2, 2]
    assert embeddings["split"].tolist() == ["train", "test"]
    assert summary["models"]["MF"]["embedding_dim"] == 2

    predictions = pd.read_parquet(tmp_path / "out" / "go_predictions.parquet")
    assert len(predictions) == 2
    assert set(predictions["go_id"]) == {"GO:2"}

    metadata = json.loads((tmp_path / "out" / "metadata.json").read_text(encoding="utf-8"))
    assert metadata["dataset_version"] == "v1.0-demo100"
    sample = json.loads((tmp_path / "sample.json").read_text(encoding="utf-8"))
    assert sample["proteins"][0]["uniprot_id"] == "P1"

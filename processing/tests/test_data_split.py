"""Tests for the PPD-9 split helpers."""

from __future__ import annotations

from pathlib import Path

import pytest

from data_split.core import (
    assign_splits,
    build_split_frame,
    filter_labels,
    group_clusters,
    label_distribution,
    leakage_hits,
    move_unlabeled_clusters,
    normalize_ratios,
    parse_clusters,
    read_m8,
    split_sizes,
    write_fasta,
)


def test_write_fasta_wraps_long_sequences(tmp_path: Path) -> None:
    path = tmp_path / "in.fasta"
    count = write_fasta([("P1", "acgt" * 20), ("P2", "  "), ("P3", "MKV")], path)

    text = path.read_text(encoding="ascii")
    assert count == 2
    assert text.startswith(">P1\nACGT")
    assert text.count("\n>") == 1
    assert text.endswith(">P3\nMKV\n")
    assert all(len(line) <= 60 for line in text.splitlines() if not line.startswith(">"))


def test_parse_clusters_reads_member_to_cluster(tmp_path: Path) -> None:
    path = tmp_path / "clusters_cluster.tsv"
    path.write_text("repA\tP1\nrepA\tP2\nrepB\tP3\n", encoding="utf-8")

    clusters = parse_clusters(path)

    assert clusters == {"P1": "repA", "P2": "repA", "P3": "repB"}


def test_parse_clusters_rejects_duplicate_member(tmp_path: Path) -> None:
    path = tmp_path / "clusters_cluster.tsv"
    path.write_text("repA\tP1\nrepB\tP1\n", encoding="utf-8")

    with pytest.raises(ValueError, match="two clusters"):
        parse_clusters(path)


def test_normalize_ratios_rejects_wrong_names() -> None:
    with pytest.raises(ValueError, match="exactly"):
        normalize_ratios({"train": 1.0, "test": 1.0})


def test_assign_splits_keeps_clusters_together_and_hits_ratios() -> None:
    clusters = {"P1": "c1", "P2": "c1", "P3": "c1"}
    clusters.update({f"Q{index}": f"q{index}" for index in range(97)})

    assignments = assign_splits(clusters, {"train": 0.8, "val": 0.1, "test": 0.1}, seed=7)

    assert len(assignments) == 100
    assert len({assignments["P1"], assignments["P2"], assignments["P3"]}) == 1
    sizes = split_sizes(assignments)
    assert sum(sizes.values()) == 100
    assert sizes["test"] >= 5 and sizes["val"] >= 5
    assert sizes["train"] < 90


def test_assign_splits_is_reproducible_with_seed() -> None:
    clusters = {f"P{index}": f"c{index}" for index in range(40)}

    first = assign_splits(clusters, seed=3)
    second = assign_splits(clusters, seed=3)
    other = assign_splits(clusters, seed=4)

    assert first == second
    assert first != other


def test_move_unlabeled_clusters_moves_whole_cluster() -> None:
    clusters = {"P1": "c1", "P2": "c1", "P3": "c2"}
    assignments = {"P1": "train", "P2": "train", "P3": "train"}

    updated, moved = move_unlabeled_clusters(assignments, clusters, ["P1"])

    assert moved == ["c2"]
    assert updated == {"P1": "train", "P2": "train", "P3": "val"}
    assert assignments["P3"] == "train"


def test_group_clusters_sorts_members() -> None:
    groups = group_clusters({"P2": "c1", "P1": "c1", "P3": "c2"})

    assert groups == {"c1": ["P1", "P2"], "c2": ["P3"]}


def test_build_split_frame_columns() -> None:
    frame = build_split_frame({"P1": "train"}, {"P1": "c1"}, "v9", 4)

    assert list(frame.columns) == [
        "uniprot_id",
        "cluster_id",
        "split",
        "dataset_version",
        "seed",
    ]
    assert frame.iloc[0].to_dict()["seed"] == 4


def test_filter_labels_drops_iea_and_flags_ipi() -> None:
    import pandas as pd

    frame = pd.DataFrame(
        {
            "uniprot_id": ["P1", "P1", "P1"],
            "go_id": ["GO:1", "GO:2", "GO:3"],
            "namespace": ["MF", "MF", "BP"],
            "evidence_code": ["IEA", "IPI", "IDA"],
        }
    )

    filtered = filter_labels(frame)

    assert filtered["go_id"].tolist() == ["GO:2", "GO:3"]
    assert filtered["ipi_flag"].tolist() == [True, False]


def test_label_distribution_counts_per_namespace() -> None:
    import pandas as pd

    splits = pd.DataFrame({"uniprot_id": ["P1", "P2"], "split": ["train", "test"]})
    labels = pd.DataFrame(
        {
            "uniprot_id": ["P1", "P1", "P2"],
            "go_id": ["GO:1", "GO:1", "GO:2"],
            "namespace": ["MF", "MF", "BP"],
        }
    )

    report = label_distribution(splits, labels)

    # Duplicate GO rows are counted once, so the repeat of GO:1 does not inflate.
    assert report["train"]["annotations"] == 1
    assert report["train"]["namespaces"]["MF"] == {
        "proteins": 1,
        "annotations": 1,
        "terms": 1,
    }
    assert report["test"]["namespaces"]["BP"]["terms"] == 1


def test_read_m8_skips_short_lines(tmp_path: Path) -> None:
    path = tmp_path / "hits.m8"
    path.write_text(
        "P1\tP2\t0.95\t100\t1\t0\t1\t100\t1\t100\t1e-40\t200\n"
        "broken line\n",
        encoding="utf-8",
    )

    rows = read_m8(path)

    assert rows == [
        {
            "query": "P1",
            "target": "P2",
            "identity": 0.95,
            "alnlen": 100,
            "qstart": 1,
            "qend": 100,
            "evalue": 1e-40,
        }
    ]


def test_leakage_hits_applies_identity_and_coverage() -> None:
    rows = [
        {"query": "P1", "target": "P2", "identity": 0.9, "alnlen": 90, "qstart": 1, "qend": 90, "evalue": 0.0},
        {"query": "P3", "target": "P4", "identity": 0.9, "alnlen": 20, "qstart": 1, "qend": 20, "evalue": 0.0},
        {"query": "P5", "target": "P6", "identity": 0.1, "alnlen": 100, "qstart": 1, "qend": 100, "evalue": 0.0},
    ]
    lengths = {"P1": 90, "P3": 200, "P5": 100}

    hits = leakage_hits(rows, lengths, min_identity=0.3, min_coverage=0.8)

    assert [hit["query"] for hit in hits] == ["P1"]
    assert hits[0]["coverage"] == 1.0

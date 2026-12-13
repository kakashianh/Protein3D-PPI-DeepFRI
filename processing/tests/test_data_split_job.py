"""Tests for the PPD-9 split job (no MMseqs2, no PostgreSQL)."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from data_split.job import JobSettings, MMseqsRunner, run


def _write_inputs(root: Path, count: int = 12) -> list[str]:
    interim = root / "interim"
    interim.mkdir(parents=True, exist_ok=True)
    ids = [f"P{index:02d}" for index in range(count)]
    proteins = pd.DataFrame(
        {
            "uniprot_id": ids,
            "sequence": ["MKVAAIL" * 12] * count,
            "length": [96] * count,
        }
    )
    (interim / "proteins").mkdir(parents=True, exist_ok=True)
    (interim / "go_annotations").mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pandas(proteins, preserve_index=False), interim / "proteins" / "part.parquet")
    labels = pd.DataFrame(
        {
            "uniprot_id": ids * 2,
            "go_id": ["GO:0001"] * count + ["GO:0002"] * count,
            "namespace": ["MF"] * count + ["BP"] * count,
            "evidence_code": ["IDA"] * count + ["IEA"] * count,
            "qualifier": ["enables"] * (count * 2),
            "is_negative": [False] * (count * 2),
        }
    )
    pq.write_table(pa.Table.from_pandas(labels, preserve_index=False), interim / "go_annotations" / "part.parquet")
    return ids


def _write_clusters(root: Path, ids: list[str]) -> Path:
    path = root / "clusters_cluster.tsv"
    lines = []
    for index, uniprot_id in enumerate(ids):
        representative = ids[(index // 3) * 3]
        lines.append(f"{representative}\t{uniprot_id}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _settings(root: Path, ids: list[str], clusters: Path, **extra) -> JobSettings:
    return JobSettings(
        data_root=root,
        ids=ids,
        clusters_tsv=clusters,
        skip_leakage=True,
        database_url=None,
        dataset_version="vtest",
        seed=5,
        **extra,
    )


def test_run_writes_splits_and_metadata(tmp_path: Path) -> None:
    ids = _write_inputs(tmp_path)
    clusters = _write_clusters(tmp_path, ids)

    summary = run(_settings(tmp_path, ids, clusters))

    output = tmp_path / "processed" / "splits"
    splits = pd.read_parquet(output / "splits.parquet")
    assert summary["proteins"] == len(ids)
    assert summary["clusters"] == 4
    assert len(splits) == len(ids)
    assert set(splits["split"]) <= {"train", "val", "test"}
    assert splits["dataset_version"].unique().tolist() == ["vtest"]
    assert splits["seed"].unique().tolist() == [5]
    # One cluster per three IDs, so the cluster sizes are 3 and the splits stay whole.
    grouped = splits.groupby("cluster_id")["split"].nunique()
    assert grouped.max() == 1

    filtered = pd.read_parquet(output / "go_annotations_filtered.parquet")
    assert set(filtered["evidence_code"]) == {"IDA"}
    assert (output / "label_filter.yaml").exists()
    assert (output / "leakage_report.txt").exists()
    assert (output / "go_annotations_filtered.parquet").exists()

    metadata = json.loads((output / "metadata.json").read_text(encoding="utf-8"))
    assert metadata["dataset_version"] == "vtest"
    assert metadata["labels_before"] == len(ids) * 2
    assert metadata["labels_after"] == len(ids)
    assert metadata["split_checksum"]
    assert summary["database_rows"] is False


def test_run_is_reproducible_with_same_seed(tmp_path: Path) -> None:
    ids = _write_inputs(tmp_path)
    clusters = _write_clusters(tmp_path, ids)

    run(_settings(tmp_path, ids, clusters))
    first = json.loads((tmp_path / "processed" / "splits" / "metadata.json").read_text(encoding="utf-8"))
    run(_settings(tmp_path, ids, clusters))
    second = json.loads((tmp_path / "processed" / "splits" / "metadata.json").read_text(encoding="utf-8"))

    assert first["split_checksum"] == second["split_checksum"]
    assert first["split_sizes"] == second["split_sizes"]


def test_run_reports_unknown_ids(tmp_path: Path) -> None:
    ids = _write_inputs(tmp_path)
    clusters = _write_clusters(tmp_path, ids)

    summary = run(_settings(tmp_path, ids + ["QX99"], clusters))

    assert summary["proteins"] == len(ids)
    assert any("not in the proteins table" in warning for warning in summary["warnings"])


def test_runner_builds_docker_command(tmp_path: Path) -> None:
    runner = MMseqsRunner(root=tmp_path, docker_image="img:test")

    command = runner.command(["easy-cluster", str(tmp_path / "in.fasta"), str(tmp_path / "out")])

    assert command == [
        "docker",
        "run",
        "--rm",
        "-v",
        f"{tmp_path.resolve()}:/data",
        "img:test",
        "easy-cluster",
        "/data/in.fasta",
        "/data/out",
    ]


def test_runner_uses_local_binary(tmp_path: Path) -> None:
    runner = MMseqsRunner(root=tmp_path, executable="mmseqs")

    assert runner.command(["easy-cluster", "in.fasta", "out"]) == [
        "mmseqs",
        "easy-cluster",
        "in.fasta",
        "out",
    ]

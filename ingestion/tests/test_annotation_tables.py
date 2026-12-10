from __future__ import annotations

from pathlib import Path

from annotation_crawler.parquet_writer import (
    GO_ANNOTATION_SCHEMA,
    PPI_EDGE_SCHEMA,
    PROTEIN_SCHEMA,
    ParquetWriter,
    count_rows,
    read_rows,
)
from annotation_crawler.stats import compute_stats, write_stats


def test_writer_and_reader_round_trip(tmp_path: Path) -> None:
    rows = [
        {
            "uniprot_id": "P04637",
            "entry_name": "P53_HUMAN",
            "gene_name": "TP53",
            "sequence": "MEEPQ",
            "length": 5,
            "source_version": "2026_04",
            "download_date": "2026-12-10",
        }
    ]
    writer = ParquetWriter(tmp_path / "proteins", PROTEIN_SCHEMA, rows_per_file=1)
    files = writer.write(rows)

    assert len(files) == 1
    assert count_rows(tmp_path / "proteins") == 1
    assert list(read_rows(tmp_path / "proteins"))[0]["uniprot_id"] == "P04637"


def test_writer_replaces_old_parts(tmp_path: Path) -> None:
    writer = ParquetWriter(tmp_path / "proteins", PROTEIN_SCHEMA, rows_per_file=1)
    base = {
        "uniprot_id": "P1",
        "entry_name": "X",
        "gene_name": "",
        "sequence": "AAA",
        "length": 3,
        "source_version": "v1",
        "download_date": "2026-12-10",
    }
    writer.write([base, dict(base, uniprot_id="P2")])
    writer.write([base])

    assert count_rows(tmp_path / "proteins") == 1


def test_compute_stats(tmp_path: Path) -> None:
    protein = {
        "uniprot_id": "P04637",
        "entry_name": "P53_HUMAN",
        "gene_name": "TP53",
        "sequence": "MEEPQ",
        "length": 5,
        "source_version": "2026_04",
        "download_date": "2026-12-10",
    }
    ParquetWriter(tmp_path / "proteins", PROTEIN_SCHEMA).write([protein])
    ParquetWriter(tmp_path / "go_annotations", GO_ANNOTATION_SCHEMA).write(
        [
            {
                "uniprot_id": "P04637",
                "go_id": "GO:0008150",
                "go_name": "biological_process",
                "namespace": "BP",
                "evidence_code": "IEA",
                "qualifier": "involved_in",
                "is_negative": False,
                "source": "GOA",
                "source_version": "2026-12-02",
                "download_date": "2026-12-10",
            }
        ]
    )
    ParquetWriter(tmp_path / "ppi_edges", PPI_EDGE_SCHEMA).write(
        [
            {
                "protein_a": "P00533",
                "protein_b": "P04637",
                "combined_score": 900,
                "source": "STRING",
                "source_version": "v12.0",
                "download_date": "2026-12-10",
            }
        ]
    )

    stats = write_stats(tmp_path)

    assert stats["counts"] == {"proteins": 1, "go_annotations": 1, "ppi_edges": 1}
    assert stats["go"]["iea_count"] == 1
    assert stats["go"]["namespaces"] == {"BP": 1}
    assert stats["ppi"]["proteins_in_protein_table"] == 1
    assert (tmp_path / "data_stats.json").is_file()
    assert compute_stats(tmp_path)["counts"]["proteins"] == 1


def test_stats_on_empty_directory(tmp_path: Path) -> None:
    stats = compute_stats(tmp_path)
    assert stats["counts"] == {"proteins": 0, "go_annotations": 0, "ppi_edges": 0}

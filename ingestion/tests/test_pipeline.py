from __future__ import annotations

from pathlib import Path

import pytest

from structure_crawler.client import StructureSource
from structure_crawler.db import InMemoryRepository
from structure_crawler.pipeline import StructureCrawler
from structure_crawler.store import FileStore

VALID_CIF = b"data_TEST\nloop_\n_atom_site.group_PDB\nATOM 1 CA GLY A 1\n"


class FakeFetcher:
    def __init__(self, content: bytes = VALID_CIF) -> None:
        self.content = content
        self.urls: list[str] = []

    def get_bytes(self, url: str) -> bytes:
        self.urls.append(url)
        return self.content


class FakeRCSB:
    def __init__(self, source: StructureSource | None) -> None:
        self.source = source

    def resolve_pdb(self, uniprot_id: str) -> StructureSource | None:
        return self.source


class FakeAlphaFold:
    def __init__(self, source: StructureSource | None) -> None:
        self.source = source

    def resolve_alphafold(self, uniprot_id: str) -> StructureSource | None:
        return self.source


PDB_SOURCE = StructureSource("pdb", "1BBB", "2010-05-05", "https://files.test/1BBB.cif")
AF_SOURCE = StructureSource("alphafold", "AF-P00533-F1", "6", "https://af.test/AF-P00533-F1-model_v6.cif")


def build(tmp_path: Path, content: bytes = VALID_CIF, pdb=PDB_SOURCE, af=AF_SOURCE, workers: int = 2):
    store = FileStore(tmp_path, "raw")
    repo = InMemoryRepository()
    crawler = StructureCrawler(
        fetcher=FakeFetcher(content),
        rcsb=FakeRCSB(pdb),
        alphafold=FakeAlphaFold(af),
        store=store,
        repo=repo,
        workers=workers,
    )
    return crawler, repo, store


def test_downloads_pdb_file_and_records_metadata(tmp_path: Path) -> None:
    crawler, repo, store = build(tmp_path)

    results = crawler.run(["P00533"])

    assert [item.status for item in results] == ["downloaded"]
    crowd = store.root / "raw" / "P00533"
    assert (crowd / "pdb_1BBB.cif").read_bytes() == VALID_CIF
    assert (crowd / "manifest.json").is_file()
    record = repo.get("P00533")
    assert record is not None
    assert record["source"] == "pdb"
    assert record["source_id"] == "1BBB"
    assert record["file_path"] == "raw/P00533/pdb_1BBB.cif"
    assert record["status"] == "downloaded"
    assert len(record["file_sha256"]) == 64


def test_falls_back_to_alphafold_when_no_pdb(tmp_path: Path) -> None:
    crawler, repo, _ = build(tmp_path, pdb=None)

    results = crawler.run(["P00533"])

    assert results[0].status == "downloaded"
    assert results[0].source == "alphafold"
    assert repo.get("P00533")["source_version"] == "6"


def test_second_run_is_idempotent(tmp_path: Path) -> None:
    crawler, repo, _ = build(tmp_path)

    first = crawler.run(["P00533"])
    second = crawler.run(["P00533"])

    assert first[0].status == "downloaded"
    assert second[0].status == "skipped"
    assert len(list((tmp_path / "raw").rglob("*.cif"))) == 1
    assert repo.get("P00533")["attempts"] == 1


def test_redownloads_when_file_is_gone(tmp_path: Path) -> None:
    crawler, _, store = build(tmp_path)
    crawler.run(["P00533"])
    store.absolute("raw/P00533/pdb_1BBB.cif").unlink()

    results = crawler.run(["P00533"])

    assert results[0].status == "downloaded"
    assert store.absolute("raw/P00533/pdb_1BBB.cif").is_file()


def test_invalid_file_is_recorded_as_failed(tmp_path: Path) -> None:
    crawler, repo, _ = build(tmp_path, content=b"<html>403 Forbidden</html>")

    results = crawler.run(["P00533"])

    assert results[0].status == "failed"
    assert "InvalidStructureFile" in results[0].error
    record = repo.get("P00533")
    assert record["status"] == "failed"
    assert record["attempts"] == 1


def test_no_source_available_is_failed(tmp_path: Path) -> None:
    crawler, repo, _ = build(tmp_path, pdb=None, af=None)

    results = crawler.run(["Q00000"])

    assert results[0].status == "failed"
    assert "NoStructureFound" in results[0].error
    assert repo.list_ids_by_status("failed") == ["Q00000"]


def test_retry_failed_filters_input(tmp_path: Path) -> None:
    crawler, repo, _ = build(tmp_path, pdb=None, af=None)
    crawler.run(["Q00000", "Q11111"])

    crawler._rcsb = FakeRCSB(PDB_SOURCE)  # type: ignore[attr-defined]
    results = crawler.run(["Q00000", "Q11111"], retry_failed=True, limit=1)

    assert len(results) == 1
    assert results[0].uniprot_id == "Q00000"
    assert results[0].status == "downloaded"


def test_limit_and_duplicates(tmp_path: Path) -> None:
    crawler, _, _ = build(tmp_path)

    results = crawler.run(["P00533", "P00533", "P12345"], limit=1)

    assert [item.uniprot_id for item in results] == ["P00533"]


@pytest.mark.parametrize("workers", [1, 4])
def test_workers_do_not_change_result(tmp_path: Path, workers: int) -> None:
    crawler, repo, _ = build(tmp_path, workers=workers)

    results = crawler.run(["P00533", "P12345"])

    assert [item.status for item in results] == ["downloaded", "downloaded"]
    assert sorted(repo.records) == ["P00533", "P12345"]

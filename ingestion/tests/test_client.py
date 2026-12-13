from __future__ import annotations

import httpx

from structure_crawler.client import (
    AlphaFoldClient,
    HttpFetcher,
    RCSBClient,
    looks_like_mmcif,
)

SEARCH_URL = "https://search.test/query"
ENTRY_URL = "https://data.test/entry"
FILE_URL = "https://files.test"
AF_URL = "https://af.test/api/prediction"


def make_fetcher(handler) -> HttpFetcher:
    return HttpFetcher(
        timeout_seconds=5,
        retries=3,
        retry_wait_seconds=0.001,
        rate_limit_per_second=0,
        transport=httpx.MockTransport(handler),
    )


def make_rcsb(handler, candidates: int = 5) -> RCSBClient:
    return RCSBClient(
        make_fetcher(handler),
        search_url=SEARCH_URL,
        entry_url=ENTRY_URL,
        file_url=FILE_URL,
        max_candidates=candidates,
    )


def test_resolve_pdb_picks_best_resolution() -> None:
    def handler(request: httpx.Request) -> httpx.Response:
        if request.url.path == "/query":
            return httpx.Response(200, json={"result_set": [{"identifier": "1AAA"}, {"identifier": "1BBB"}]})
        if request.url.path == "/entry/1AAA":
            return httpx.Response(
                200,
                json={
                    "rcsb_entry_info": {"resolution_combined": [3.0], "deposited_polymer_monomer_count": 300},
                    "rcsb_accession_info": {"initial_release_date": "2001-01-01T00:00:00Z"},
                },
            )
        if request.url.path == "/entry/1BBB":
            return httpx.Response(
                200,
                json={
                    "rcsb_entry_info": {"resolution_combined": [1.5], "deposited_polymer_monomer_count": 120},
                    "rcsb_accession_info": {"initial_release_date": "2010-05-05T00:00:00Z"},
                },
            )
        raise AssertionError(f"unexpected request {request.url}")

    source = make_rcsb(handler).resolve_pdb("P00533")
    assert source is not None
    assert source.source == "pdb"
    assert source.source_id == "1BBB"
    assert source.source_version == "2010-05-05"
    assert source.url == "https://files.test/1BBB.cif"


def test_resolve_pdb_returns_none_on_404() -> None:
    def handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(404, json={"total_count": 0})

    assert make_rcsb(handler).resolve_pdb("Q99999") is None


def test_resolve_pdb_returns_none_on_204() -> None:
    def handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(204)

    assert make_rcsb(handler).resolve_pdb("Q99999") is None


def test_resolve_pdb_retries_server_errors() -> None:
    calls = {"count": 0}

    def handler(request: httpx.Request) -> httpx.Response:
        if request.url.path == "/query":
            calls["count"] += 1
            if calls["count"] < 3:
                return httpx.Response(503)
            return httpx.Response(
                200,
                json={"result_set": [{"identifier": "2CCC"}]},
            )
        return httpx.Response(
            200,
            json={
                "rcsb_entry_info": {"resolution_combined": [2.0]},
                "rcsb_accession_info": {"initial_release_date": "2015-01-01"},
            },
        )

    source = make_rcsb(handler).resolve_pdb("P12345")
    assert source is not None
    assert source.source_id == "2CCC"
    assert calls["count"] == 3


def test_resolve_pdb_skips_entry_without_metadata() -> None:
    def handler(request: httpx.Request) -> httpx.Response:
        if request.url.path == "/query":
            return httpx.Response(200, json={"result_set": [{"identifier": "9ZZZ"}, {"identifier": "3DDD"}]})
        if request.url.path == "/entry/9ZZZ":
            return httpx.Response(404)
        return httpx.Response(
            200,
            json={
                "rcsb_entry_info": {"resolution_combined": [2.4]},
                "rcsb_accession_info": {"initial_release_date": "2018-01-01"},
            },
        )

    source = make_rcsb(handler).resolve_pdb("P99999")
    assert source is not None
    assert source.source_id == "3DDD"


def test_resolve_alphafold_uses_prediction_url() -> None:
    def handler(request: httpx.Request) -> httpx.Response:
        assert request.url.path == "/api/prediction/P00533"
        return httpx.Response(
            200,
            json=[
                {
                    "modelEntityId": "AF-P00533-F1",
                    "latestVersion": 6,
                    "uniprotStart": 1,
                    "uniprotEnd": 1210,
                    "cifUrl": "https://af.test/files/AF-P00533-F1-model_v6.cif",
                }
            ],
        )

    source = AlphaFoldClient(make_fetcher(handler), prediction_url=AF_URL).resolve_alphafold("P00533")
    assert source is not None
    assert source.source == "alphafold"
    assert source.source_id == "AF-P00533-F1"
    assert source.source_version == "6"
    assert source.url.endswith("model_v6.cif")


def test_resolve_alphafold_returns_none_when_missing() -> None:
    def handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(404, json={"error": "not found"})

    assert AlphaFoldClient(make_fetcher(handler), prediction_url=AF_URL).resolve_alphafold("Q00000") is None


def test_looks_like_mmcif() -> None:
    assert looks_like_mmcif(b"data_AF-P00533-F1\n_atom_site.group_PDB\n")
    assert not looks_like_mmcif(b"<html>403 Forbidden</html>")


def test_looks_like_mmcif_accepts_long_header() -> None:
    # Large PDB entries put _atom_site far past the first megabyte.
    header = b"data_9N9J\n" + b"# comment line padding\n" * 120_000
    assert looks_like_mmcif(header + b"_atom_site.group_PDB\n")

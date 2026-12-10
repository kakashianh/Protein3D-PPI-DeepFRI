from __future__ import annotations

import httpx

from structure_crawler.client import HttpFetcher

from annotation_crawler.uniprot import UniProtCrawler, parse_tsv

HEADER = "Entry\tEntry Name\tGene Names\tSequence\tLength\n"
PAGE_1 = HEADER + (
    "P04637\tP53_HUMAN\tTP53\tMEEPQSDPSV\t10\n"
    "P00533\tEGFR_HUMAN\tEGFR ERBB\tMRPSGTAR\t8\n"
)
PAGE_2 = HEADER + (
    "P00533\tEGFR_HUMAN\tEGFR\tMRPSGTAR\t8\n"
    "Q00000\tEMPTY_HUMAN\tEMPTY\t\t0\n"
    "P38398\tBRCA1_HUMAN\tBRCA1\tMDLSALR\t7\n"
)


def make_fetcher(handler) -> HttpFetcher:
    return HttpFetcher(
        retries=1,
        retry_wait_seconds=0.001,
        rate_limit_per_second=0,
        transport=httpx.MockTransport(handler),
    )


def test_parse_tsv_reads_columns_and_skips_empty_sequence() -> None:
    rows = parse_tsv(PAGE_2)
    assert [row["uniprot_id"] for row in rows] == ["P00533", "P38398"]
    assert rows[0]["gene_name"] == "EGFR"
    assert rows[0]["length"] == 8
    assert rows[1]["entry_name"] == "BRCA1_HUMAN"


def test_fetch_follows_cursor_and_deduplicates() -> None:
    calls: list[str] = []

    def handler(request: httpx.Request) -> httpx.Response:
        calls.append(str(request.url))
        if "cursor=abc" in str(request.url):
            return httpx.Response(
                200,
                text=PAGE_2,
                headers={"X-UniProt-Release": "2026_04"},
            )
        return httpx.Response(
            200,
            text=PAGE_1,
            headers={
                "X-UniProt-Release": "2026_04",
                "Link": '<https://rest.test/uniprot?cursor=abc&fields=accession,id>; rel="next"',
            },
        )

    crawler = UniProtCrawler(
        make_fetcher(handler),
        search_url="https://rest.test/uniprot?query=human&format=tsv",
        page_size=2,
    )
    rows, version, download_date = crawler.fetch()

    assert [row["uniprot_id"] for row in rows] == ["P04637", "P00533", "P38398"]
    assert version == "2026_04"
    assert len(download_date) == 10
    assert len(calls) == 2
    assert "size=2" in calls[0]


def test_fetch_limit_stops_early() -> None:
    def handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(
            200,
            text=PAGE_1,
            headers={
                "X-UniProt-Release": "2026_04",
                "Link": '<https://rest.test/uniprot?cursor=abc&fields=accession,id>; rel="next"',
            },
        )

    crawler = UniProtCrawler(make_fetcher(handler), search_url="https://rest.test/uniprot", page_size=2)
    rows, _, _ = crawler.fetch(limit=1)

    assert len(rows) == 1
    assert rows[0]["uniprot_id"] == "P04637"

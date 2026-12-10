from __future__ import annotations

import gzip
import json
from pathlib import Path

from annotation_crawler.cli import main


class FakeResponse:
    def __init__(self, content: bytes, headers: dict[str, str] | None = None) -> None:
        self.content = content
        self.text = content.decode("utf-8")
        self.headers = headers or {}


class FakeFetcher:
    """Returns canned bytes for each URL and counts calls."""

    def __init__(self, routes: dict[str, bytes]) -> None:
        self.routes = routes
        self.calls: list[str] = []

    def _match(self, url: str) -> bytes:
        for prefix, payload in self.routes.items():
            if url.startswith(prefix) or prefix in url:
                return payload
        raise AssertionError(f"unexpected URL {url}")

    def get(self, url: str) -> FakeResponse:
        self.calls.append(url)
        headers = {"X-UniProt-Release": "2026_04"}
        return FakeResponse(self._match(url), headers)

    def get_bytes(self, url: str) -> bytes:
        self.calls.append(url)
        return self._match(url)


UNIPROT_TSV = (
    "Entry\tEntry Name\tGene Names\tSequence\tLength\n"
    "P04637\tP53_HUMAN\tTP53\tMEEPQ\t5\n"
    "P00533\tEGFR_HUMAN\tEGFR\tMRPSG\t5\n"
)

GAF = """!gaf-version: 2.2
!date-generated: 2026-12-02 02:31
UniProtKB\tP04637\tP53_HUMAN\tinvolved_in\tGO:0008150\tGO_REF:1\tIEA\t\tP\tp53\tTP53\tprotein\ttaxon:9606\t20260101\tUniProt\t\t
UniProtKB\tQ99999\tOTHER\tlocated_in\tGO:0005575\tGO_REF:3\tIPI\t\tC\tx\tX\tprotein\ttaxon:9606\t20260101\tUniProt\t\t
"""

OBO = """format-version: 1.2

[Term]
id: GO:0008150
name: biological_process
namespace: biological_process
"""

ALIASES = """#string_protein_id\talias\tsource
9606.ENSP1\tP04637\tUniProt_AC
9606.ENSP2\tP00533\tUniProt_AC
"""

LINKS = """protein1 protein2 combined_score
9606.ENSP1 9606.ENSP2 900
"""


def gzip_bytes(text: str) -> bytes:
    return gzip.compress(text.encode("utf-8"))


def write_config(tmp_path: Path) -> Path:
    config = tmp_path / "config.yaml"
    config.write_text(
        f"""
paths:
  data_root: "{(tmp_path / 'data').as_posix()}"
  raw_dir: raw
  interim_dir: interim
annotation_crawler:
  page_size: 10
  string_score_threshold: 700
sources:
  uniprot_search_url: "https://fake.test/uniprot?query=human&format=tsv"
  goa_gaf_url: "https://fake.test/goa_human.gaf.gz"
  go_obo_url: "https://fake.test/go-basic.obo"
  string_links_url: "https://fake.test/9606.protein.links.v12.0.txt.gz"
  string_aliases_url: "https://fake.test/9606.protein.aliases.v12.0.txt.gz"
""",
        encoding="utf-8",
    )
    return config


def test_main_runs_all_sources(tmp_path: Path) -> None:
    config = write_config(tmp_path)
    fetcher = FakeFetcher(
        {
            "https://fake.test/uniprot": UNIPROT_TSV.encode(),
            "https://fake.test/goa_human.gaf.gz": gzip_bytes(GAF),
            "https://fake.test/go-basic.obo": OBO.encode(),
            "https://fake.test/9606.protein.links.v12.0.txt.gz": gzip_bytes(LINKS),
            "https://fake.test/9606.protein.aliases.v12.0.txt.gz": gzip_bytes(ALIASES),
        }
    )

    exit_code = main(["--config", str(config), "--source", "all"], fetcher=fetcher)

    assert exit_code == 0
    interim = tmp_path / "data" / "interim"
    assert (interim / "proteins").is_dir()
    assert (interim / "go_annotations").is_dir()
    assert (interim / "ppi_edges").is_dir()

    stats = json.loads((interim / "data_stats.json").read_text(encoding="utf-8"))
    assert stats["counts"] == {"proteins": 2, "go_annotations": 1, "ppi_edges": 1}
    assert stats["ppi"]["source_versions"] == ["v12.0"]

    meta = json.loads((interim / "sources.json").read_text(encoding="utf-8"))
    assert meta["uniprot"]["version"] == "2026_04"
    assert meta["goa"]["version"] == "2026-12-02 02:31"


def test_main_reuses_downloaded_files(tmp_path: Path) -> None:
    config = write_config(tmp_path)
    fetcher = FakeFetcher(
        {
            "https://fake.test/uniprot": UNIPROT_TSV.encode(),
            "https://fake.test/goa_human.gaf.gz": gzip_bytes(GAF),
            "https://fake.test/go-basic.obo": OBO.encode(),
            "https://fake.test/9606.protein.links.v12.0.txt.gz": gzip_bytes(LINKS),
            "https://fake.test/9606.protein.aliases.v12.0.txt.gz": gzip_bytes(ALIASES),
        }
    )
    main(["--config", str(config), "--source", "goa"], fetcher=fetcher)
    first_calls = len(fetcher.calls)

    main(["--config", str(config), "--source", "goa"], fetcher=fetcher)

    assert len(fetcher.calls) == first_calls

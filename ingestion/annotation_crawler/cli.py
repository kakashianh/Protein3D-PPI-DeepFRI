"""Command line entry point for the annotation crawler (PPD-6)."""

from __future__ import annotations

import argparse
import json
import logging
import os
import sys
from collections.abc import Iterable, Iterator
from pathlib import Path
from urllib.parse import urlsplit

from structure_crawler.client import HttpFetcher

from .config import Config, load_config
from .goa import build_annotations, goa_version, load_protein_ids
from .parquet_writer import (
    GO_ANNOTATION_SCHEMA,
    PPI_EDGE_SCHEMA,
    PROTEIN_SCHEMA,
    ParquetWriter,
    read_rows,
)
from .stats import write_stats
from .string import iter_edges, load_alias_map, source_version
from .uniprot import UniProtCrawler

logger = logging.getLogger("annotation_crawler")


def download_source(fetcher, url: str, directory: Path, refresh: bool = False) -> Path:
    """Download a source file once; reuse the local copy unless ``refresh``."""
    filename = Path(urlsplit(url).path).name
    dest = Path(directory) / filename
    if dest.is_file() and dest.stat().st_size > 0 and not refresh:
        logger.info("reuse %s", dest)
        return dest

    dest.parent.mkdir(parents=True, exist_ok=True)
    data = fetcher.get_bytes(url)
    tmp = dest.with_name(dest.name + ".tmp")
    tmp.write_bytes(data)
    os.replace(tmp, dest)
    logger.info("downloaded %s (%.1f MB)", url, len(data) / 1_000_000)
    return dest


def _write_counted(writer: ParquetWriter, rows: Iterable[dict]) -> tuple[int, list[Path]]:
    count = 0

    def counted() -> Iterator[dict]:
        nonlocal count
        for row in rows:
            count += 1
            yield row

    files = writer.write(counted())
    return count, files


def _load_meta(path: Path) -> dict:
    if path.is_file():
        return json.loads(path.read_text(encoding="utf-8"))
    return {}


def _save_meta(path: Path, meta: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(meta, indent=2), encoding="utf-8")


def crawl_uniprot(config: Config, fetcher, interim: Path, limit: int | None) -> dict:
    crawler = UniProtCrawler(
        fetcher,
        search_url=config.sources.uniprot_search_url,
        page_size=config.crawler.page_size,
        max_pages=config.crawler.max_pages,
    )
    rows, version, today = crawler.fetch(limit=limit)
    writer = ParquetWriter(interim / "proteins", PROTEIN_SCHEMA)
    files = writer.write(rows)
    return {"rows": len(rows), "files": len(files), "version": version, "download_date": today}


def crawl_goa(config: Config, fetcher, interim: Path, sources_dir: Path, refresh: bool) -> dict:
    gaf = download_source(fetcher, config.sources.goa_gaf_url, sources_dir, refresh)
    obo = download_source(fetcher, config.sources.go_obo_url, sources_dir, refresh)

    protein_ids: set[str] | None
    if (interim / "proteins").is_dir():
        protein_ids = load_protein_ids(interim)
        logger.info("goa: filter by %d proteins from the proteins table", len(protein_ids))
    else:
        protein_ids = None
        logger.warning("goa: no proteins table, keep all annotations")

    rows = build_annotations(gaf, obo, protein_ids)
    writer = ParquetWriter(interim / "go_annotations", GO_ANNOTATION_SCHEMA)
    count, files = _write_counted(writer, rows)
    return {"rows": count, "files": len(files), "version": goa_version(gaf)}


def crawl_string(config: Config, fetcher, interim: Path, sources_dir: Path, refresh: bool) -> dict:
    links = download_source(fetcher, config.sources.string_links_url, sources_dir, refresh)
    aliases = download_source(fetcher, config.sources.string_aliases_url, sources_dir, refresh)
    protein_ids = load_protein_ids(interim) if (interim / "proteins").is_dir() else None
    alias_map = load_alias_map(aliases, protein_ids=protein_ids)

    rows = iter_edges(
        links,
        alias_map,
        threshold=config.crawler.string_score_threshold,
    )
    writer = ParquetWriter(interim / "ppi_edges", PPI_EDGE_SCHEMA)
    count, files = _write_counted(writer, rows)
    return {"rows": count, "files": len(files), "version": source_version(links)}


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="python -m annotation_crawler",
        description="Build protein, GO annotation and PPI tables for PPD-6.",
    )
    parser.add_argument(
        "--source",
        choices=["uniprot", "goa", "string", "all"],
        default="all",
        help="which source to crawl (default: all)",
    )
    parser.add_argument("--limit", type=int, help="limit UniProt proteins (smoke test)")
    parser.add_argument("--config", help="path to config.yaml")
    parser.add_argument(
        "--refresh",
        action="store_true",
        help="download source files again instead of reusing local copies",
    )
    parser.add_argument("--verbose", action="store_true")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None, fetcher=None) -> int:
    args = parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )
    config = load_config(args.config)
    interim = config.paths.data_root / config.paths.interim_dir
    sources_dir = config.paths.data_root / config.paths.raw_dir / "sources"
    meta_path = interim / "sources.json"
    meta = _load_meta(meta_path)

    own_fetcher = fetcher is None
    if fetcher is None:
        fetcher = HttpFetcher(
            timeout_seconds=config.crawler.timeout_seconds,
            retries=config.crawler.retries,
            retry_wait_seconds=config.crawler.retry_wait_seconds,
            rate_limit_per_second=config.crawler.rate_limit_per_second,
            user_agent=config.crawler.user_agent,
        )

    summary: dict = {}
    try:
        if args.source in ("uniprot", "all"):
            result = crawl_uniprot(config, fetcher, interim, args.limit)
            meta["uniprot"] = {
                "url": config.sources.uniprot_search_url,
                "version": result["version"],
                "download_date": result["download_date"],
            }
            summary["proteins"] = result

        if args.source in ("goa", "all"):
            result = crawl_goa(config, fetcher, interim, sources_dir, args.refresh)
            meta["goa"] = {
                "url": config.sources.goa_gaf_url,
                "version": result["version"],
                "download_date": _today(),
            }
            summary["go_annotations"] = result

        if args.source in ("string", "all"):
            result = crawl_string(config, fetcher, interim, sources_dir, args.refresh)
            meta["string"] = {
                "url": config.sources.string_links_url,
                "version": result["version"],
                "download_date": _today(),
            }
            summary["ppi_edges"] = result

        _save_meta(meta_path, meta)
        stats = write_stats(interim)
        summary["stats_file"] = str(interim / "data_stats.json")
        summary["counts"] = stats["counts"]
    finally:
        if own_fetcher:
            fetcher.close()

    print(json.dumps(summary, indent=2))
    return 0


def _today() -> str:
    from datetime import date

    return date.today().isoformat()


if __name__ == "__main__":
    sys.exit(main())

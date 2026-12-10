"""Command line entry point for the structure crawler."""

from __future__ import annotations

import argparse
import logging
import re
import sys
from pathlib import Path

from .client import AlphaFoldClient, HttpFetcher, RCSBClient
from .config import Config, load_config
from .db import InMemoryRepository, ProteinRepository
from .pipeline import CrawlResult, StructureCrawler
from .store import FileStore

logger = logging.getLogger("structure_crawler")

UNIPROT_PATTERN = re.compile(r"^[A-Z0-9]{6,10}$")
HEADER_VALUES = {"uniprot_id", "uniprot", "uniprotid", "accession", "id"}


def read_ids(path: str | Path) -> list[str]:
    """Read accession IDs from a CSV file or a plain list (one per line)."""
    ids: list[str] = []
    for raw_line in Path(path).read_text(encoding="utf-8-sig").splitlines():
        value = raw_line.split(",")[0].strip().strip('"')
        if not value or value.lower() in HEADER_VALUES:
            continue
        if not UNIPROT_PATTERN.match(value):
            logger.warning("skip invalid accession %r", value)
            continue
        ids.append(value)
    return list(dict.fromkeys(ids))


def build_crawler(config: Config, dry_run: bool = False) -> tuple[StructureCrawler, HttpFetcher, ProteinRepository]:
    fetcher = HttpFetcher(
        timeout_seconds=config.crawler.timeout_seconds,
        retries=config.crawler.retries,
        retry_wait_seconds=config.crawler.retry_wait_seconds,
        rate_limit_per_second=config.crawler.rate_limit_per_second,
        user_agent=config.crawler.user_agent,
    )
    rcsb = RCSBClient(
        fetcher,
        search_url=config.network.rcsb_search_url,
        entry_url=config.network.rcsb_entry_url,
        file_url=config.network.rcsb_file_url,
        max_candidates=config.crawler.max_pdb_candidates,
    )
    alphafold = AlphaFoldClient(fetcher, prediction_url=config.network.alphafold_prediction_url)
    store = FileStore(config.paths.data_root, raw_dir=config.paths.raw_dir)
    if dry_run:
        repo: ProteinRepository = InMemoryRepository()
    else:
        repo = ProteinRepository(config.database.url)
        repo.init_schema()
    crawler = StructureCrawler(
        fetcher=fetcher,
        rcsb=rcsb,
        alphafold=alphafold,
        store=store,
        repo=repo,
        workers=config.crawler.workers,
    )
    return crawler, fetcher, repo


def format_summary(results: list[CrawlResult]) -> str:
    if not results:
        return "no proteins to crawl"
    downloaded = sum(1 for item in results if item.status == "downloaded")
    skipped = sum(1 for item in results if item.status == "skipped")
    failed = [item for item in results if item.status == "failed"]
    lines = [f"downloaded={downloaded} skipped={skipped} failed={len(failed)}"]
    for item in failed:
        lines.append(f"  FAILED {item.uniprot_id}: {item.error}")
    return "\n".join(lines)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="python -m structure_crawler",
        description="Download mmCIF structures for a list of UniProt IDs.",
    )
    parser.add_argument("--input", help="CSV file or newline list of UniProt IDs")
    parser.add_argument("--limit", type=int, help="only crawl the first N proteins")
    parser.add_argument(
        "--retry-failed",
        action="store_true",
        help="only crawl proteins with status='failed' in the database",
    )
    parser.add_argument("--config", help="path to config.yaml")
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="download files but do not write to PostgreSQL",
    )
    parser.add_argument(
        "--init-db",
        action="store_true",
        help="create tables and exit",
    )
    parser.add_argument("--verbose", action="store_true", help="debug logging")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )
    config = load_config(args.config)

    if args.init_db:
        repo = ProteinRepository(config.database.url)
        try:
            repo.init_schema()
        finally:
            repo.close()
        print("schema ready")
        return 0

    ids: list[str] = []
    if args.input:
        ids = read_ids(args.input)
    if args.retry_failed and not ids:
        if args.dry_run:
            logger.error("--retry-failed needs --input when running with --dry-run")
            return 2
        repo = ProteinRepository(config.database.url)
        try:
            ids = repo.list_ids_by_status("failed")
        finally:
            repo.close()
    if not ids:
        logger.error("no input IDs; use --input FILE")
        return 2
    if args.retry_failed:
        logger.info("restricting to %d failed proteins from the database", len(ids))

    crawler, fetcher, repo = build_crawler(config, dry_run=args.dry_run)
    try:
        results = crawler.run(ids, limit=args.limit, retry_failed=args.retry_failed)
    finally:
        fetcher.close()
        repo.close()

    print(format_summary(results))
    return 1 if any(item.status == "failed" for item in results) else 0


if __name__ == "__main__":
    sys.exit(main())

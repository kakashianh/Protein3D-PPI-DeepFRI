"""Crawler pipeline: resolve source, download, validate, record."""

from __future__ import annotations

import logging
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import httpx

from .client import AlphaFoldClient, HttpFetcher, RCSBClient, StructureSource, looks_like_mmcif
from .db import ProteinRepository
from .store import FileStore

logger = logging.getLogger(__name__)


class NoStructureFound(RuntimeError):
    """Neither RCSB PDB nor AlphaFold DB has a structure."""


class InvalidStructureFile(RuntimeError):
    """Downloaded bytes are not a usable mmCIF file."""


@dataclass
class CrawlResult:
    uniprot_id: str
    status: str  # downloaded | skipped | failed
    source: str | None = None
    source_id: str | None = None
    file_path: str | None = None
    error: str | None = None


class StructureCrawler:
    def __init__(
        self,
        fetcher: HttpFetcher,
        rcsb: RCSBClient,
        alphafold: AlphaFoldClient,
        store: FileStore,
        repo: ProteinRepository,
        workers: int = 4,
    ) -> None:
        self._fetcher = fetcher
        self._rcsb = rcsb
        self._alphafold = alphafold
        self._store = store
        self._repo = repo
        self._workers = max(1, workers)

    def run(
        self,
        uniprot_ids: list[str],
        limit: int | None = None,
        retry_failed: bool = False,
    ) -> list[CrawlResult]:
        ids = list(dict.fromkeys(uid.strip() for uid in uniprot_ids if uid.strip()))
        if retry_failed:
            known_failed = set(self._repo.list_ids_by_status("failed"))
            ids = [uid for uid in ids if uid in known_failed]
        if limit is not None:
            ids = ids[:limit]

        logger.info("crawling %d proteins with %d workers", len(ids), self._workers)
        if not ids:
            return []

        with ThreadPoolExecutor(max_workers=self._workers) as pool:
            results = list(pool.map(self._process, ids))

        downloaded = sum(1 for item in results if item.status == "downloaded")
        skipped = sum(1 for item in results if item.status == "skipped")
        failed = sum(1 for item in results if item.status == "failed")
        logger.info("done: %d downloaded, %d skipped, %d failed", downloaded, skipped, failed)
        return results

    def _process(self, uniprot_id: str) -> CrawlResult:
        existing = self._repo.get(uniprot_id)
        if existing and existing.get("status") == "downloaded" and existing.get("file_path"):
            current = self._store.sha256_of(existing["file_path"])
            if current and current == existing.get("file_sha256"):
                logger.info("%s: already downloaded, skip", uniprot_id)
                return CrawlResult(
                    uniprot_id=uniprot_id,
                    status="skipped",
                    source=existing.get("source"),
                    source_id=existing.get("source_id"),
                    file_path=existing.get("file_path"),
                )

        try:
            source = self._resolve(uniprot_id)
            data = self._fetcher.get_bytes(source.url)
            if not looks_like_mmcif(data):
                raise InvalidStructureFile(f"downloaded file is not mmCIF: {source.url}")

            relative_path = self._store.relative_path(uniprot_id, source)
            digest = self._store.save(
                relative_path,
                data,
                manifest={
                    "uniprot_id": uniprot_id,
                    "source": source.source,
                    "source_id": source.source_id,
                    "source_version": source.source_version,
                    "url": source.url,
                },
            )
            self._repo.mark_downloaded(
                uniprot_id=uniprot_id,
                source=source.source,
                source_id=source.source_id,
                source_version=source.source_version,
                file_path=relative_path,
                file_sha256=digest,
            )
            logger.info(
                "%s: downloaded %s %s (v%s)",
                uniprot_id,
                source.source,
                source.source_id,
                source.source_version,
            )
            return CrawlResult(
                uniprot_id=uniprot_id,
                status="downloaded",
                source=source.source,
                source_id=source.source_id,
                file_path=relative_path,
            )
        except (httpx.HTTPError, RuntimeError, OSError, ValueError) as exc:
            message = f"{type(exc).__name__}: {exc}"
            logger.error("%s: failed — %s", uniprot_id, message)
            self._repo.mark_failed(uniprot_id, message)
            return CrawlResult(uniprot_id=uniprot_id, status="failed", error=message)

    def _resolve(self, uniprot_id: str) -> StructureSource:
        source = self._rcsb.resolve_pdb(uniprot_id)
        if source is not None:
            return source

        logger.info("%s: falling back to AlphaFold DB", uniprot_id)
        source = self._alphafold.resolve_alphafold(uniprot_id)
        if source is None:
            raise NoStructureFound("no structure in RCSB PDB or AlphaFold DB")
        return source

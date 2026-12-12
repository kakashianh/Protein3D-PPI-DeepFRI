"""HTTP clients for RCSB PDB and AlphaFold DB."""

from __future__ import annotations

import logging
import threading
import time
from dataclasses import dataclass
from typing import Any

import httpx
from tenacity import Retrying, retry_if_exception, stop_after_attempt, wait_exponential_jitter

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class StructureSource:
    """A concrete mmCIF file to download."""

    source: str  # "pdb" or "alphafold"
    source_id: str
    source_version: str
    url: str


class RateLimiter:
    """Spaces requests evenly across threads."""

    def __init__(self, per_second: float) -> None:
        self._interval = 1.0 / per_second if per_second > 0 else 0.0
        self._next_at = 0.0
        self._lock = threading.Lock()

    def wait(self) -> None:
        if self._interval <= 0:
            return
        with self._lock:
            now = time.monotonic()
            delay = max(0.0, self._next_at - now)
            self._next_at = max(now, self._next_at) + self._interval
        if delay:
            time.sleep(delay)


def _is_retryable(exc: BaseException) -> bool:
    if isinstance(exc, (httpx.TimeoutException, httpx.TransportError)):
        return True
    if isinstance(exc, httpx.HTTPStatusError):
        status = exc.response.status_code
        return status == 429 or status >= 500
    return False


class HttpFetcher:
    """Small httpx wrapper with retry, timeout and rate limit."""

    def __init__(
        self,
        timeout_seconds: float = 30.0,
        retries: int = 3,
        retry_wait_seconds: float = 1.0,
        rate_limit_per_second: float = 5.0,
        user_agent: str = "structure-crawler/0.1",
        transport: httpx.BaseTransport | None = None,
    ) -> None:
        self._limiter = RateLimiter(rate_limit_per_second)
        self._retries = max(1, retries)
        self._retry_wait = max(0.0, retry_wait_seconds)
        self._client = httpx.Client(
            timeout=timeout_seconds,
            headers={"User-Agent": user_agent},
            follow_redirects=True,
            transport=transport,
        )

    def close(self) -> None:
        self._client.close()

    def __enter__(self) -> "HttpFetcher":
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()

    def _run(self, call):
        retrying = Retrying(
            stop=stop_after_attempt(self._retries),
            wait=wait_exponential_jitter(multiplier=self._retry_wait, max=10.0),
            retry=retry_if_exception(_is_retryable),
            reraise=True,
        )
        return retrying(call)

    def _request(self, method: str, url: str, payload: dict[str, Any] | None = None) -> httpx.Response:
        self._limiter.wait()

        def call() -> httpx.Response:
            response = self._client.request(method, url, json=payload)
            response.raise_for_status()
            return response

        return self._run(call)

    def get(self, url: str) -> httpx.Response:
        return self._request("GET", url)

    def post_json(self, url: str, payload: dict[str, Any]) -> httpx.Response:
        return self._request("POST", url, payload)

    def get_json(self, url: str) -> Any:
        return self.get(url).json()

    def get_bytes(self, url: str) -> bytes:
        return self.get(url).content


class RCSBClient:
    """Resolves a UniProt accession to the best RCSB PDB entry."""

    def __init__(self, fetcher: HttpFetcher, search_url: str, entry_url: str, file_url: str, max_candidates: int = 5) -> None:
        self._fetcher = fetcher
        self._search_url = search_url
        self._entry_url = entry_url
        self._file_url = file_url
        self._max_candidates = max(1, max_candidates)

    def resolve_pdb(self, uniprot_id: str) -> StructureSource | None:
        try:
            response = self._fetcher.post_json(
                self._search_url,
                {
                    "query": {
                        "type": "terminal",
                        "service": "text",
                        "parameters": {
                            "attribute": "rcsb_polymer_entity_container_identifiers"
                            ".reference_sequence_identifiers.database_accession",
                            "operator": "exact_match",
                            "value": uniprot_id,
                        },
                    },
                    "return_type": "entry",
                    "request_options": {
                        "paginate": {"start": 0, "rows": self._max_candidates},
                        # Best experimental resolution first; the per-entry
                        # metadata below still decides when resolution is tied.
                        "sort": [
                            {
                                "sort_by": "rcsb_entry_info.diffrn_resolution_high.value",
                                "direction": "asc",
                            }
                        ],
                    },
                },
            )
        except httpx.HTTPStatusError as exc:
            if exc.response.status_code == 404:
                logger.info("%s: no PDB entry found", uniprot_id)
                return None
            raise

        # RCSB answers 204 with an empty body when an accession has no match.
        if response.status_code == 204 or not response.content:
            logger.info("%s: no PDB entry found", uniprot_id)
            return None

        identifiers = [item["identifier"] for item in response.json().get("result_set", [])]
        if not identifiers:
            return None

        best: tuple[tuple, str, dict] | None = None
        for pdb_id in identifiers:
            try:
                meta = self._fetcher.get_json(f"{self._entry_url}/{pdb_id}")
            except httpx.HTTPStatusError as exc:
                logger.warning("%s: cannot read metadata for %s (%s)", uniprot_id, pdb_id, exc)
                continue
            score = self._score(meta)
            if best is None or score < best[0]:
                best = (score, pdb_id, meta)

        if best is None:
            return None

        _, pdb_id, meta = best
        version = (
            meta.get("rcsb_accession_info", {}).get("initial_release_date")
            or meta.get("rcsb_accession_info", {}).get("deposit_date")
            or "unknown"
        )
        return StructureSource(
            source="pdb",
            source_id=pdb_id,
            source_version=str(version)[:10],
            url=f"{self._file_url}/{pdb_id}.cif",
        )

    @staticmethod
    def _score(meta: dict) -> tuple:
        info = meta.get("rcsb_entry_info", {}) or {}
        resolution = info.get("resolution_combined")
        value: float | None = None
        if isinstance(resolution, list) and resolution:
            value = min(resolution)
        elif isinstance(resolution, (int, float)):
            value = float(resolution)
        size = int(info.get("deposited_polymer_monomer_count") or 0)
        if value is None:
            return (1, 0.0, -size)
        return (0, value, -size)


class AlphaFoldClient:
    """Resolves a UniProt accession to the current AlphaFold model."""

    def __init__(self, fetcher: HttpFetcher, prediction_url: str) -> None:
        self._fetcher = fetcher
        self._prediction_url = prediction_url

    def resolve_alphafold(self, uniprot_id: str) -> StructureSource | None:
        try:
            data = self._fetcher.get_json(f"{self._prediction_url}/{uniprot_id}")
        except httpx.HTTPStatusError as exc:
            if exc.response.status_code == 404:
                logger.info("%s: no AlphaFold model", uniprot_id)
                return None
            raise

        if not isinstance(data, list) or not data:
            return None

        def span(entry: dict) -> int:
            return int(entry.get("uniprotEnd") or 0) - int(entry.get("uniprotStart") or 0)

        entry = max(data, key=span)
        version = str(entry.get("latestVersion") or "unknown")
        url = entry.get("cifUrl") or (
            "https://alphafold.ebi.ac.uk/files/"
            f"AF-{uniprot_id}-F1-model_v{version}.cif"
        )
        return StructureSource(
            source="alphafold",
            source_id=str(entry.get("modelEntityId") or f"AF-{uniprot_id}-F1"),
            source_version=version,
            url=str(url),
        )


def looks_like_mmcif(data: bytes) -> bool:
    """Cheap sanity check before keeping a downloaded file."""
    head = data[:4_096].decode("utf-8", errors="replace").lstrip()
    # Large entries put _atom_site far past the header, so search the whole file.
    return head.startswith("data_") and b"_atom_site." in data

"""UniProt crawl: reviewed human proteins, sequence and gene name."""

from __future__ import annotations

import logging
import re
from datetime import date
from urllib.parse import urlencode, urlsplit, parse_qsl, urlunsplit

from structure_crawler.client import HttpFetcher

logger = logging.getLogger(__name__)

COLUMN_MAP = {
    "Entry": "uniprot_id",
    "Entry Name": "entry_name",
    "Gene Names": "gene_name",
    "Sequence": "sequence",
    "Length": "length",
}


def parse_tsv(text: str) -> list[dict]:
    """Parse a UniProt TSV page. Returns rows with empty sequences removed."""
    lines = [line for line in text.splitlines() if line.strip()]
    if not lines:
        return []
    header = lines[0].split("\t")
    indexes = {name: header.index(name) for name in COLUMN_MAP if name in header}
    missing = set(COLUMN_MAP) - set(indexes)
    if missing:
        raise ValueError(f"UniProt TSV is missing columns: {sorted(missing)}")

    rows: list[dict] = []
    for line in lines[1:]:
        values = line.split("\t")
        if len(values) < len(header):
            values += [""] * (len(header) - len(values))
        row = {field: values[indexes[name]].strip() for name, field in COLUMN_MAP.items()}
        if not row["uniprot_id"] or not row["sequence"]:
            continue
        row["length"] = int(row["length"] or len(row["sequence"]))
        row["gene_name"] = row["gene_name"].split(" ")[0] if row["gene_name"] else ""
        rows.append(row)
    return rows


NEXT_LINK = re.compile(r'<([^>]+)>\s*;\s*rel="next"')


def _next_link(response) -> str | None:
    # A plain split on "," breaks URLs such as fields=accession,id.
    match = NEXT_LINK.search(response.headers.get("Link", ""))
    return match.group(1) if match else None


def _page_url(base_url: str, size: int) -> str:
    parts = urlsplit(base_url)
    query = dict(parse_qsl(parts.query))
    query["size"] = str(size)
    return urlunsplit((parts.scheme, parts.netloc, parts.path, urlencode(query), parts.fragment))


class UniProtCrawler:
    def __init__(self, fetcher: HttpFetcher, search_url: str, page_size: int = 500, max_pages: int = 0) -> None:
        self._fetcher = fetcher
        self._search_url = search_url
        self._page_size = max(1, page_size)
        self._max_pages = max(0, max_pages)

    def fetch(self, limit: int | None = None) -> tuple[list[dict], str, str]:
        """Return ``(rows, source_version, download_date)``."""
        url = _page_url(self._search_url, self._page_size)
        seen: set[str] = set()
        rows: list[dict] = []
        version = "unknown"
        page = 0

        while url:
            if limit is not None and len(rows) >= limit:
                break
            if self._max_pages and page >= self._max_pages:
                break
            response = self._fetcher.get(url)
            version = response.headers.get("X-UniProt-Release", version)
            page += 1

            for raw in parse_tsv(response.text):
                if raw["uniprot_id"] in seen:
                    continue
                seen.add(raw["uniprot_id"])
                raw["source_version"] = version
                raw["download_date"] = date.today().isoformat()
                rows.append(raw)
                if limit is not None and len(rows) >= limit:
                    break

            url = _next_link(response)
            if url:
                parts = urlsplit(url)
                query = dict(parse_qsl(parts.query))
                query["size"] = str(self._page_size)
                url = urlunsplit((parts.scheme, parts.netloc, parts.path, urlencode(query), parts.fragment))

        if limit is not None:
            rows = rows[:limit]
        logger.info("uniprot: %d proteins, release %s", len(rows), version)
        return rows, version, date.today().isoformat()

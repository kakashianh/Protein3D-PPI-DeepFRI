"""GOA crawl: GO annotations from the human GAF file."""

from __future__ import annotations

import gzip
import logging
from collections.abc import Iterator
from datetime import date
from pathlib import Path

from .parquet_writer import read_rows

logger = logging.getLogger(__name__)

ASPECT_TO_NAMESPACE = {"P": "BP", "F": "MF", "C": "CC"}
OBO_NAMESPACE_TO_SHORT = {
    "biological_process": "BP",
    "molecular_function": "MF",
    "cellular_component": "CC",
}

GAF_COLUMNS = 17


def load_obo_terms(path: Path) -> dict[str, dict[str, str]]:
    """Read ``[Term]`` blocks from a GO OBO file."""
    terms: dict[str, dict[str, str]] = {}
    current: dict[str, str] | None = None
    with Path(path).open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line == "[Term]":
                current = {}
                continue
            if line.startswith("["):
                current = None
                continue
            if current is None or not line or line.startswith("!"):
                continue
            key, _, value = line.partition(": ")
            if key == "id":
                current["id"] = value
            elif key == "name":
                current["name"] = value
            elif key == "namespace":
                current["namespace"] = OBO_NAMESPACE_TO_SHORT.get(value, "")
            elif key == "is_obsolete" and value == "true":
                current["obsolete"] = "true"
            if current.get("id") and "id" in current and key == "id":
                terms[current["id"]] = current
    return terms


def read_gaf_header(path: Path) -> dict[str, str]:
    """Read the ``!key: value`` header lines at the top of a GAF file."""
    header: dict[str, str] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.startswith("!"):
                break
            key, _, value = line[1:].strip().partition(": ")
            if value:
                header[key] = value
    return header


def parse_gaf(
    path: Path,
    terms: dict[str, dict[str, str]] | None = None,
    protein_ids: set[str] | None = None,
) -> Iterator[dict]:
    """Yield annotation rows from a GAF 2.2 file."""
    terms = terms or {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("!"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < GAF_COLUMNS:
                continue
            uniprot_id = fields[1].strip()
            if not uniprot_id or (protein_ids is not None and uniprot_id not in protein_ids):
                continue

            qualifiers = [item for item in fields[3].split("|") if item]
            term = terms.get(fields[4].strip(), {})
            yield {
                "uniprot_id": uniprot_id,
                "go_id": fields[4].strip(),
                "go_name": term.get("name", ""),
                "namespace": term.get("namespace") or ASPECT_TO_NAMESPACE.get(fields[8].strip(), ""),
                "evidence_code": fields[6].strip(),
                "qualifier": "|".join(qualifiers),
                "is_negative": "NOT" in qualifiers,
                "source": "GOA",
            }


def goa_version(path: Path) -> str:
    header = read_gaf_header(path)
    version = header.get("date-generated") or header.get("go-version") or "unknown"
    return str(version)


def load_protein_ids(interim_dir: Path) -> set[str]:
    rows = read_rows(Path(interim_dir) / "proteins", columns=["uniprot_id"])
    return {row["uniprot_id"] for row in rows}


def build_annotations(
    gaf_path: Path,
    obo_path: Path,
    protein_ids: set[str] | None,
    limit: int | None = None,
) -> Iterator[dict]:
    terms = load_obo_terms(obo_path)
    version = goa_version(gaf_path)
    today = date.today().isoformat()
    count = 0
    for row in parse_gaf(gaf_path, terms=terms, protein_ids=protein_ids):
        row["source_version"] = version
        row["download_date"] = today
        yield row
        count += 1
        if limit is not None and count >= limit:
            break
    logger.info("goa: %d annotations, version %s", count, version)

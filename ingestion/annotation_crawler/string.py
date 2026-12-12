"""STRING crawl: PPI edges mapped from STRING IDs to UniProt IDs."""

from __future__ import annotations

import gzip
import logging
import re
from collections.abc import Iterator
from datetime import date
from pathlib import Path

logger = logging.getLogger(__name__)

VERSION_PATTERN = re.compile(r"\.v(\d+\.\d+)\.")


def load_alias_map(path: Path, protein_ids: set[str] | None = None) -> dict[str, str]:
    """Map STRING protein ID to one UniProt accession.

    The aliases file has three tab-separated columns:
    ``#string_protein_id  alias  source``. A STRING ID can list several
    accessions (isoforms). Prefer an accession that is in ``protein_ids``
    (the reviewed protein table), then the lexicographically first one.
    """
    candidates: dict[str, set[str]] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3 or fields[2] != "UniProt_AC":
                continue
            string_id, accession = fields[0].strip(), fields[1].strip()
            if string_id and accession:
                candidates.setdefault(string_id, set()).add(accession)

    mapping: dict[str, str] = {}
    for string_id, accessions in candidates.items():
        preferred = sorted(accessions & protein_ids) if protein_ids else []
        mapping[string_id] = preferred[0] if preferred else sorted(accessions)[0]

    logger.info("string: mapped %d STRING IDs to UniProt", len(mapping))
    return mapping


def source_version(path: Path) -> str:
    match = VERSION_PATTERN.search(Path(path).name)
    return f"v{match.group(1)}" if match else "unknown"


def iter_edges(
    links_path: Path,
    alias_map: dict[str, str],
    threshold: int = 700,
    protein_ids: set[str] | None = None,
) -> Iterator[dict]:
    """Yield filtered, normalised edges (``protein_a < protein_b``)."""
    version = source_version(links_path)
    unmapped = 0
    low_score = 0
    outside = 0
    self_links = 0
    merged = 0

    # Several STRING IDs can map to the same UniProt accession (isoforms).
    # Collapse them to one edge per UniProt pair and keep the best score.
    best: dict[tuple[str, str], int] = {}

    with gzip.open(links_path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip("\n").split(" ")
            if len(fields) != 3 or not fields[2].isdigit():
                continue  # header or malformed line
            score = int(fields[2])
            if score < threshold:
                low_score += 1
                continue
            left = alias_map.get(fields[0])
            right = alias_map.get(fields[1])
            if not left or not right:
                unmapped += 1
                continue
            if left == right:
                self_links += 1
                continue
            if protein_ids is not None and (left not in protein_ids or right not in protein_ids):
                outside += 1
                continue
            pair = tuple(sorted((left, right)))
            if pair in best:
                merged += 1
            if score > best.get(pair, -1):
                best[pair] = score

    for (protein_a, protein_b), score in best.items():
        yield {
            "protein_a": protein_a,
            "protein_b": protein_b,
            "combined_score": score,
            "source": "STRING",
            "source_version": version,
            "download_date": date.today().isoformat(),
        }

    logger.info(
        "string: kept %d edges (low score %d, unmapped %d, self %d, outside protein list %d, merged %d)",
        len(best),
        low_score,
        unmapped,
        self_links,
        outside,
        merged,
    )

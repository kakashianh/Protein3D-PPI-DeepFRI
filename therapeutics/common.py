"""Shared helpers for the PPD-22 modules: config, downloads and TSV parsing."""

from __future__ import annotations

import json
import time
from pathlib import Path

import requests
import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = REPO_ROOT / "therapeutics" / "config.yaml"
UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
PATH_KEYS = ("external_dir", "models_dir", "results_dir", "bins_dir")


def load_settings(path: Path | str = DEFAULT_CONFIG) -> dict:
    """Read the YAML config and resolve every path relative to the repo root."""

    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"missing config {path}")
    with path.open("r", encoding="utf-8") as handle:
        settings = yaml.safe_load(handle) or {}
    paths = settings.get("paths") or {}
    for key in PATH_KEYS:
        value = paths.get(key)
        if value is None:
            raise ValueError(f"config paths.{key} is missing")
        candidate = Path(value)
        paths[key] = candidate if candidate.is_absolute() else REPO_ROOT / candidate
    settings["paths"] = paths
    return settings


def ensure_dir(path: Path) -> Path:
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)
    return path


def write_json(path: Path, payload: dict) -> None:
    path = Path(path)
    ensure_dir(path.parent)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False), encoding="utf-8")


def download_file(url: str, path: Path, timeout: int = 120, force: bool = False, session=None) -> dict:
    """Download ``url`` to ``path``; reuse the local file when it already exists."""

    path = Path(path)
    if path.is_file() and path.stat().st_size > 0 and not force:
        return {
            "url": url,
            "path": str(path),
            "bytes": path.stat().st_size,
            "downloaded": False,
        }
    ensure_dir(path.parent)
    client = session or requests
    tmp = path.with_name(path.name + ".part")
    started = time.perf_counter()
    try:
        with client.get(url, stream=True, timeout=timeout) as response:
            response.raise_for_status()
            with tmp.open("wb") as handle:
                for chunk in response.iter_content(chunk_size=1 << 16):
                    if chunk:
                        handle.write(chunk)
        if tmp.stat().st_size == 0:
            raise ValueError(f"downloaded file is empty: {url}")
        tmp.replace(path)
    except Exception:
        if tmp.exists():
            tmp.unlink()
        raise
    return {
        "url": url,
        "path": str(path),
        "bytes": path.stat().st_size,
        "downloaded": True,
        "seconds": round(time.perf_counter() - started, 2),
    }


def parse_tsv(text: str, required: tuple[str, ...] = ("Entry", "Sequence")) -> list[dict]:
    """Parse a tab-separated table whose first row is the header."""

    lines = [line for line in text.splitlines() if line.strip()]
    if not lines:
        raise ValueError("TSV text is empty")
    header = lines[0].split("\t")
    for column in required:
        if column not in header:
            raise ValueError(f"TSV header has no '{column}' column")
    rows = []
    for line in lines[1:]:
        values = line.split("\t")
        if len(values) != len(header):
            continue
        rows.append(dict(zip(header, values)))
    if not rows:
        raise ValueError("TSV has no data rows")
    return rows


def fetch_uniprot_tsv(
    query: str,
    fields: str,
    size: int,
    base_url: str = UNIPROT_SEARCH_URL,
    timeout: int = 90,
    session=None,
) -> list[dict]:
    """Fetch one UniProt search page (max 500 rows) as TSV rows."""

    size = int(size)
    if size < 1 or size > 500:
        raise ValueError(f"UniProt page size must be in [1, 500], got {size}")
    client = session or requests
    response = client.get(
        base_url,
        params={"query": query, "format": "tsv", "fields": fields, "size": size},
        timeout=timeout,
    )
    response.raise_for_status()
    return parse_tsv(response.text, required=("Entry", "Sequence"))

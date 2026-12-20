"""Map GO IDs to human-readable names (OBO first, DeepFRI predictions fallback)."""

from __future__ import annotations

import threading
from functools import lru_cache
from pathlib import Path


def _load_obo_names(path: Path) -> dict[str, str]:
    """Read ``[Term]`` blocks of a go-basic.obo file, skipping obsolete terms."""

    if not path.is_file():
        return {}
    names: dict[str, str] = {}
    block: dict[str, str] = {}
    in_term = False

    def flush() -> None:
        go_id = block.get("id")
        name = block.get("name")
        if go_id and name and block.get("obsolete") != "true":
            names[go_id] = name

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if line.startswith("["):
                if in_term:
                    flush()
                in_term = line == "[Term]"
                block = {}
                continue
            if not in_term or not line or line.startswith("!"):
                continue
            key, _, value = line.partition(": ")
            if key in ("id", "name") and value:
                block[key] = value
            elif key == "is_obsolete" and value.strip() == "true":
                block["obsolete"] = "true"
    if in_term:
        flush()
    return names


def _load_deepfri_names(path: Path | None) -> dict[str, str]:
    if path is None or not path.exists():
        return {}
    try:
        import pyarrow.parquet as pq

        if path.is_dir():
            table = pq.ParquetDataset(path).read(columns=["go_id", "go_name"])
        else:
            table = pq.read_table(path, columns=["go_id", "go_name"])
        data = table.to_pydict()
    except Exception:  # noqa: BLE001 - names are optional metadata
        return {}
    names: dict[str, str] = {}
    for go_id, go_name in zip(data.get("go_id", []), data.get("go_name", [])):
        text = "" if go_name is None else str(go_name)
        if text:
            names[str(go_id)] = text
    return names


@lru_cache(maxsize=8)
def _cached_obo_names(obo_path: str) -> dict[str, str]:
    return _load_obo_names(Path(obo_path))


class GoNameLookup:
    """Cached lookup of GO ID -> GO name; the OBO file is authoritative."""

    def __init__(self, obo_path: Path, deepfri_go_predictions: Path | None = None):
        self._names = _cached_obo_names(str(Path(obo_path)))
        self._fallback_path = (
            Path(deepfri_go_predictions) if deepfri_go_predictions else None
        )
        self._fallback: dict[str, str] | None = None
        self._lock = threading.Lock()

    def lookup(self, go_id: str) -> str:
        key = str(go_id)
        name = self._names.get(key)
        if name:
            return name
        if self._fallback is None:
            with self._lock:
                if self._fallback is None:
                    self._fallback = _load_deepfri_names(self._fallback_path)
        return self._fallback.get(key, "")

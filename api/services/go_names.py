"""Map GO IDs to human-readable names (OBO first, DeepFRI predictions fallback)."""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import pyarrow.parquet as pq


def _load_obo_names(path: Path) -> dict[str, str]:
    """Read ``[Term]`` blocks of a go-basic.obo file, skipping obsolete terms."""

    if not path.is_file():
        return {}
    names: dict[str, str] = {}
    block: dict[str, str] = {}

    def flush() -> None:
        go_id = block.get("id")
        name = block.get("name")
        if go_id and name and block.get("obsolete") != "true":
            names[go_id] = name

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if line == "[Term]":
                flush()
                block = {}
                continue
            if line.startswith("["):
                flush()
                block = {}
                continue
            if not line or line.startswith("!"):
                continue
            key, _, value = line.partition(": ")
            if key in ("id", "name") and value:
                block[key] = value
            elif key == "is_obsolete" and value.strip() == "true":
                block["obsolete"] = "true"
    flush()
    return names


def _load_deepfri_names(path: Path | None) -> dict[str, str]:
    if path is None or not path.exists():
        return {}
    try:
        if path.is_dir():
            table = pq.ParquetDataset(path).read(columns=["go_id", "go_name"])
        else:
            table = pq.read_table(path, columns=["go_id", "go_name"])
        frame = table.to_pandas()
    except Exception:  # noqa: BLE001 - names are optional metadata
        return {}
    names: dict[str, str] = {}
    for go_id, go_name in zip(frame["go_id"], frame["go_name"]):
        text = "" if go_name is None else str(go_name)
        if text:
            names[str(go_id)] = text
    return names


@lru_cache(maxsize=8)
def _load_names(obo_path: str, deepfri_go_predictions: str) -> dict[str, str]:
    names = _load_deepfri_names(Path(deepfri_go_predictions) if deepfri_go_predictions else None)
    # OBO is authoritative and also covers terms that DeepFRI top-10 never lists.
    names.update(_load_obo_names(Path(obo_path)))
    return names


class GoNameLookup:
    """Small cached lookup of GO ID -> GO name."""

    def __init__(self, obo_path: Path, deepfri_go_predictions: Path | None = None):
        self._names = _load_names(
            str(Path(obo_path)),
            str(Path(deepfri_go_predictions)) if deepfri_go_predictions else "",
        )

    def lookup(self, go_id: str) -> str:
        return self._names.get(str(go_id), "")

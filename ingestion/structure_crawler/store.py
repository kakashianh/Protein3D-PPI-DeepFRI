"""Local file storage for downloaded mmCIF files."""

from __future__ import annotations

import hashlib
import json
import os
import tempfile
from datetime import datetime, timezone
from pathlib import Path

from .client import StructureSource


class FileStore:
    """Writes files under ``data_root/raw/<uniprot>/``. Writes are atomic."""

    def __init__(self, data_root: Path, raw_dir: str = "raw") -> None:
        self.root = Path(data_root)
        self.raw_dir = raw_dir

    def relative_path(self, uniprot_id: str, source: StructureSource) -> str:
        return f"{self.raw_dir}/{uniprot_id}/{source.source}_{source.source_id}.cif"

    def absolute(self, relative_path: str) -> Path:
        return self.root / relative_path

    def save(self, relative_path: str, data: bytes, manifest: dict) -> str:
        target = self.absolute(relative_path)
        target.parent.mkdir(parents=True, exist_ok=True)
        digest = hashlib.sha256(data).hexdigest()

        fd, tmp_name = tempfile.mkstemp(dir=target.parent, suffix=".tmp")
        try:
            with os.fdopen(fd, "wb") as handle:
                handle.write(data)
                handle.flush()
                os.fsync(handle.fileno())
            os.replace(tmp_name, target)
        except BaseException:
            if os.path.exists(tmp_name):
                os.unlink(tmp_name)
            raise

        manifest_path = target.parent / "manifest.json"
        payload = dict(manifest)
        payload["sha256"] = digest
        payload["bytes"] = len(data)
        payload.setdefault("downloaded_at", datetime.now(timezone.utc).isoformat())
        tmp_manifest = manifest_path.with_suffix(".json.tmp")
        tmp_manifest.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        os.replace(tmp_manifest, manifest_path)
        return digest

    def sha256_of(self, relative_path: str) -> str | None:
        path = self.absolute(relative_path)
        if not path.is_file():
            return None
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
        return digest.hexdigest()

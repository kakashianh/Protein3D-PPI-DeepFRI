"""PPD-20: FastAPI endpoints for GO prediction and protein queries."""

from __future__ import annotations

import sys
from pathlib import Path

# Reuse the processing and graph packages from the repository root.
_REPO_ROOT = Path(__file__).resolve().parents[1]
_PROCESSING_DIR = _REPO_ROOT / "processing"
for _path in (_REPO_ROOT, _PROCESSING_DIR):
    if str(_path) not in sys.path:
        sys.path.insert(0, str(_path))

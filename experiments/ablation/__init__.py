"""PPD-19 ablation experiments: sequence / structure / PPI / fusion."""

from __future__ import annotations

import sys
from pathlib import Path

# Reuse the processing packages (go_head, gnn, evaluation) from the repo root.
_PROCESSING_DIR = Path(__file__).resolve().parents[2] / "processing"
if str(_PROCESSING_DIR) not in sys.path:
    sys.path.insert(0, str(_PROCESSING_DIR))

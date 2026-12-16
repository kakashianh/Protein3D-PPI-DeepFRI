"""A tiny DeepFRI stand-in for tests that must cross a Spark process boundary.

The class lives in an importable module because the Spark worker unpickles it
by module name. It needs no TensorFlow and no weights.
"""

from __future__ import annotations

import numpy as np


class FakePredictor:
    """Two GO terms and a two-value embedding."""

    goterms = ["GO:1", "GO:2"]
    gonames = ["one", "two"]

    def __init__(self, models_dir=None, ontology="MF"):
        self.models_dir = models_dir
        self.ontology = str(ontology).upper()
        self.model_name = f"Fake-{self.ontology}"

    def predict(self, sequence, matrix):
        if sequence.startswith("FAIL"):
            raise RuntimeError("model exploded")
        return {
            "embedding": np.array([0.6, 0.8], dtype=np.float32),
            "embedding_dim": 2,
            "go_scores": {"GO:1": 0.2, "GO:2": 0.9},
            "model_name": self.model_name,
            "tensorflow_version": "test",
        }

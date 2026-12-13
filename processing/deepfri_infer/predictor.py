"""PPD-10: thin wrapper around the pretrained DeepFRI GCN models.

Import this module only where TensorFlow is installed (the Docker image).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .core import (
    DEFAULT_CMAP_THRESHOLD,
    contact_adjacency,
    l2_normalize,
    normalize_sequence,
)

DEFAULT_MODEL_CONFIG = "model_config.json"


def _custom_objects():
    from deepfrier.layers import FuncPredictor, GraphConv, MultiGraphConv, SumPooling

    return {
        "MultiGraphConv": MultiGraphConv,
        "GraphConv": GraphConv,
        "FuncPredictor": FuncPredictor,
        "SumPooling": SumPooling,
    }


def _model_prefix(entry) -> str:
    """The config stores either a prefix string or a dict with ``model_name``."""

    if isinstance(entry, dict):
        for key in ("model_name", "model", "prefix", "path"):
            if key in entry:
                return str(entry[key])
        raise ValueError(f"cannot find a model name in {entry!r}")
    return str(entry)


def _resolve_prefix(models_dir: Path, raw: str) -> Path:
    """The config uses paths like ``./trained_models/NAME`` next to the config."""

    path = Path(raw)
    if path.is_absolute():
        return path
    parts = path.parts
    if parts and parts[0] == "trained_models":
        return models_dir.parent.joinpath(*parts)
    return models_dir / path


class DeepFRIPredictor:
    """Load the pretrained GCN models and predict one protein at a time."""

    def __init__(
        self,
        models_dir: Path,
        ontology: str = "mf",
        cmap_threshold: float = DEFAULT_CMAP_THRESHOLD,
        model_config: str = DEFAULT_MODEL_CONFIG,
    ) -> None:
        import tensorflow as tf

        self._tf = tf
        self.models_dir = Path(models_dir)
        self.ontology = ontology.lower()
        self.cmap_threshold = float(cmap_threshold)

        config_path = self.models_dir / model_config
        with config_path.open("r", encoding="utf-8") as handle:
            config = json.load(handle)
        params = config.get("gcn", config)
        self.layer_name = params.get("layer_name", "GCNN_concatenate")
        entry = params["models"][self.ontology]
        self.model_prefix = str(_resolve_prefix(self.models_dir, _model_prefix(entry)))

        self.model = tf.keras.models.load_model(
            self.model_prefix + ".hdf5", custom_objects=_custom_objects(), compile=False
        )
        with open(self.model_prefix + "_model_params.json", encoding="utf-8") as handle:
            metadata = json.load(handle)
        self.goterms = np.asarray(metadata["goterms"])
        self.gonames = np.asarray(metadata["gonames"])

        self.embedding_model = tf.keras.Model(
            inputs=self.model.inputs,
            outputs=self.model.get_layer(self.layer_name).output,
        )
        shape = self.embedding_model.output_shape
        self.embedding_dim = int(shape[-1])

    @property
    def model_name(self) -> str:
        return f"DeepFRI-GCN-{self.ontology.upper()}"

    def predict(self, sequence: str, contact_map: np.ndarray) -> dict:
        """Return ``embedding`` (float32, L2) and ``go_scores`` for one protein."""

        tf = self._tf
        seq = normalize_sequence(sequence)
        matrix = np.asarray(contact_map, dtype=np.float32)
        if matrix.shape[0] != len(seq):
            raise ValueError(
                f"sequence length {len(seq)} does not match contact map {matrix.shape}"
            )

        adjacency = contact_adjacency(matrix, self.cmap_threshold)

        from deepfrier.utils import seq2onehot

        onehot = seq2onehot(seq).reshape(1, len(seq), -1).astype(np.float32)
        inputs = [adjacency.reshape(1, *adjacency.shape), onehot]

        scores = self.model(inputs, training=False).numpy()[:, :, 0].reshape(-1)
        residue_vectors = self.embedding_model(inputs, training=False).numpy()[0]
        pooled = l2_normalize(residue_vectors.sum(axis=0))

        return {
            "embedding": pooled,
            "embedding_dim": int(pooled.shape[0]),
            "go_scores": {str(term): float(score) for term, score in zip(self.goterms, scores)},
            "model_name": self.model_name,
            "tensorflow_version": tf.__version__,
        }

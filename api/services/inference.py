"""Structure upload inference: parse mmCIF/PDB, contact map, DeepFRI GO scores."""

from __future__ import annotations

import os
import tempfile
import threading
import time
from pathlib import Path

import numpy as np

from ..config import DEFAULT_MODEL_VERSION, Settings
from ..errors import ApiError
from ..validation import normalize_uniprot_id
from .go_names import GoNameLookup

STRUCTURE_SUFFIXES = (".pdb", ".cif", ".mmcif")


class InferenceService:
    """Parse an uploaded structure and call the PPD-10/PPD-11 DeepFRI predictor."""

    def __init__(
        self,
        settings: Settings,
        names: GoNameLookup | None = None,
        predictor_factory=None,
        model_version: str = DEFAULT_MODEL_VERSION,
    ):
        self.settings = settings
        self._names = names or GoNameLookup(
            settings.go_obo_path, settings.deepfri_go_predictions
        )
        self._predictor_factory = predictor_factory
        self._predictors: dict[str, object] = {}
        self._lock = threading.Lock()
        self.model_version = model_version

    def _default_predictor(self, namespace: str):
        from deepfri_infer.predictor import DeepFRIPredictor

        return DeepFRIPredictor(
            models_dir=self.settings.deepfri_models_dir,
            ontology=namespace,
            cmap_threshold=self.settings.cmap_threshold,
        )

    def _get_predictor(self, namespace: str):
        if namespace in self._predictors:
            return self._predictors[namespace]
        with self._lock:
            if namespace not in self._predictors:
                factory = self._predictor_factory or self._default_predictor
                try:
                    predictor = factory(namespace)
                except Exception as exc:  # noqa: BLE001
                    raise ApiError(
                        503,
                        "DEPENDENCY_UNAVAILABLE",
                        f"DeepFRI inference is not available: {exc}",
                    ) from exc
                self._predictors[namespace] = predictor
        return self._predictors[namespace]

    def _parse_structure(self, filename: str, content: bytes) -> dict:
        suffix = Path(filename).suffix.lower()
        if suffix not in STRUCTURE_SUFFIXES:
            raise ApiError(
                422,
                "INVALID_STRUCTURE_FILE",
                f"Unsupported structure file {filename!r}; use .pdb, .cif or .mmcif",
            )
        if not content:
            raise ApiError(422, "INVALID_STRUCTURE_FILE", "Uploaded file is empty")
        if len(content) > self.settings.max_upload_bytes:
            raise ApiError(
                413,
                "FILE_TOO_LARGE",
                f"File exceeds the {self.settings.max_upload_bytes} byte limit",
            )

        fd, temp_name = tempfile.mkstemp(prefix="ppd20_", suffix=suffix)
        try:
            with os.fdopen(fd, "wb") as handle:
                handle.write(content)
            from parse_cif.parser import parse_cif, parse_pdb

            if suffix == ".pdb":
                result = parse_pdb(temp_name, "UPLOAD", "upload", filename)
            else:
                result = parse_cif(temp_name, "UPLOAD", "upload", filename)
        finally:
            try:
                os.unlink(temp_name)
            except OSError:
                pass
        if result.error or result.frame.empty:
            raise ApiError(
                422,
                "INVALID_STRUCTURE_FILE",
                f"Cannot parse structure file: {result.error or 'no residues'}",
            )

        from contact_map.core import contact_map as compute_contact_map
        from deepfri_infer.core import crop_pair, sequence_from_residues

        frame = result.frame.sort_values("residue_index")
        if "is_missing_ca" in frame.columns:
            frame = frame[~frame["is_missing_ca"].astype(bool)]
        coords = frame[["ca_x", "ca_y", "ca_z"]].to_numpy(dtype=np.float64)
        if len(coords) == 0 or not np.isfinite(coords).all():
            raise ApiError(422, "INVALID_STRUCTURE_FILE", "Structure has no C-alpha coordinates")
        sequence = sequence_from_residues(result.frame)
        if not sequence or len(sequence) != len(coords):
            raise ApiError(422, "INVALID_STRUCTURE_FILE", "Could not build a sequence from residues")
        matrix = compute_contact_map(coords, threshold=self.settings.cmap_threshold)
        original_length = len(sequence)
        sequence, matrix = crop_pair(
            sequence, matrix.astype(np.float32), self.settings.max_length
        )
        return {
            "sequence": sequence,
            "matrix": np.asarray(matrix, dtype=np.float32),
            "length": len(sequence),
            "truncated": original_length > len(sequence),
        }

    def _build_records(
        self,
        uniprot_id: str,
        embeddings: dict[str, np.ndarray],
        top_terms: dict[str, list[tuple[str, float]]],
        best_namespace: str | None,
    ) -> list[dict]:
        from vector_db.schema import EMBEDDING_FIELD, PRIMARY_KEY, primary_key

        stamp = int(time.time())
        records = []
        for namespace, vector in embeddings.items():
            terms = top_terms.get(namespace, [])[:10]
            go_predicted = ",".join(f"{term}:{score:.4f}" for term, score in terms)[:1024]
            records.append(
                {
                    PRIMARY_KEY: primary_key(uniprot_id, namespace),
                    "uniprot_id": uniprot_id,
                    "namespace": namespace,
                    EMBEDDING_FIELD: [float(value) for value in vector],
                    "gene_name": "",
                    "structure_source": "upload",
                    "go_predicted": go_predicted,
                    "namespace_top": best_namespace or namespace,
                    "inference_version": self.model_version[:64],
                    "updated_at": stamp,
                }
            )
        return records

    def predict_structure(
        self,
        filename: str,
        content: bytes,
        top_k: int,
        vector_store,
        store: bool = False,
        uniprot_id: str | None = None,
    ) -> dict:
        target_id = None
        if store:
            if not uniprot_id:
                raise ApiError(
                    422, "INVALID_REQUEST", "uniprot_id is required when store=true"
                )
            target_id = normalize_uniprot_id(uniprot_id)

        parsed = self._parse_structure(filename, content)
        go_predictions: list[dict] = []
        embeddings: dict[str, np.ndarray] = {}
        top_terms: dict[str, list[tuple[str, float]]] = {}
        best_namespace: str | None = None
        best_score = -1.0

        for namespace in self.settings.namespaces:
            predictor = self._get_predictor(namespace)
            try:
                result = predictor.predict(parsed["sequence"], parsed["matrix"])
            except Exception as exc:  # noqa: BLE001
                raise ApiError(
                    503,
                    "DEPENDENCY_UNAVAILABLE",
                    f"DeepFRI inference failed for {namespace}: {exc}",
                ) from exc
            vector = np.asarray(result["embedding"], dtype=np.float32).ravel()
            if vector.size == 0 or not np.isfinite(vector).all():
                raise ApiError(
                    503,
                    "DEPENDENCY_UNAVAILABLE",
                    f"DeepFRI returned an invalid embedding for {namespace}",
                )
            embeddings[namespace] = vector
            scores = {
                str(term): float(score) for term, score in result["go_scores"].items()
            }
            names = {
                str(term): str(name or "")
                for term, name in zip(
                    getattr(predictor, "goterms", []), getattr(predictor, "gonames", [])
                )
            }
            ranked = sorted(scores.items(), key=lambda item: (-item[1], item[0]))
            top_terms[namespace] = ranked
            for term, score in ranked[:top_k]:
                go_predictions.append(
                    {
                        "go_id": term,
                        "name": names.get(term) or self._names.lookup(term),
                        "namespace": namespace,
                        "score": round(score, 6),
                    }
                )
                if score > best_score:
                    best_score, best_namespace = score, namespace

        similar = vector_store.search_by_vector(embeddings["MF"], top_k, namespace="MF")
        stored = False
        if store and target_id is not None:
            records = self._build_records(
                target_id, embeddings, top_terms, best_namespace
            )
            vector_store.upsert_records(records)
            stored = True

        return {
            "uniprot_id": target_id,
            "filename": Path(filename).name,
            "length": parsed["length"],
            "truncated": parsed["truncated"],
            "go_predictions": go_predictions,
            "similar_proteins": [
                {
                    "uniprot_id": str(hit.get("uniprot_id")),
                    "gene_name": str(hit.get("gene_name") or ""),
                    "score": round(float(hit.get("score", 0.0)), 6),
                }
                for hit in similar
            ],
            "model_version": self.model_version,
            "stored": stored,
        }

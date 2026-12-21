"""PPD-22 therapeutics serving: toxicity, DTI and docking screening."""

from __future__ import annotations

import threading
from pathlib import Path

import numpy as np
import pandas as pd

from ..config import Settings
from ..errors import ApiError

DEFAULT_ESM2_MODEL = "facebook/esm2_t6_8M_UR50D"
SEQUENCE_ALPHABET = set("ACDEFGHIKLMNPQRSTVWY")
MAX_SMILES_LENGTH = 1000
MAX_SCREEN_DRUGS = 20


def normalize_sequence(value: object, max_length: int = 2000) -> str:
    """Strip whitespace and validate a standard-amino-acid protein sequence."""

    text = "".join(str(value or "").split()).upper()
    if not text:
        raise ApiError(422, "INVALID_SEQUENCE", "Protein sequence is empty")
    if len(text) > int(max_length):
        raise ApiError(
            422,
            "INVALID_SEQUENCE",
            f"Protein sequence exceeds {int(max_length)} residues",
        )
    invalid = sorted(set(text) - SEQUENCE_ALPHABET)
    if invalid:
        raise ApiError(
            422,
            "INVALID_SEQUENCE",
            "Protein sequence has invalid characters: "
            + "".join(invalid[:5])
            + "; use the 20 standard amino acids",
        )
    return text


def normalize_smiles(value: object) -> str:
    """Strip and check a SMILES string before RDKit parsing."""

    text = str(value or "").strip()
    if not text:
        raise ApiError(422, "INVALID_SMILES", "SMILES is empty")
    if len(text) > MAX_SMILES_LENGTH:
        raise ApiError(
            422,
            "INVALID_SMILES",
            f"SMILES exceeds {MAX_SMILES_LENGTH} characters",
        )
    return text


class ESM2Embedder:
    """Lazy mean-pooled ESM-2 encoder, same pooling as the training features."""

    def __init__(self, model_name: str = DEFAULT_ESM2_MODEL, batch_size: int = 8):
        self.model_name = str(model_name)
        self.batch_size = max(1, int(batch_size))
        self._tokenizer = None
        self._model = None
        self._torch = None
        self._lock = threading.Lock()

    def _ensure_loaded(self) -> None:
        if self._model is not None:
            return
        with self._lock:
            if self._model is not None:
                return
            try:
                import torch
                from transformers import AutoModel, AutoTokenizer
            except Exception as exc:  # noqa: BLE001
                raise ApiError(
                    503,
                    "DEPENDENCY_UNAVAILABLE",
                    f"ESM-2 dependencies are not available: {exc}",
                ) from exc
            try:
                tokenizer = AutoTokenizer.from_pretrained(self.model_name)
                model = AutoModel.from_pretrained(self.model_name)
            except Exception as exc:  # noqa: BLE001
                raise ApiError(
                    503,
                    "DEPENDENCY_UNAVAILABLE",
                    f"Cannot load ESM-2 model {self.model_name}: {exc}",
                ) from exc
            model.eval()
            self._torch = torch
            self._tokenizer = tokenizer
            self._model = model

    def _max_residues(self) -> int:
        model_limit = int(self._model.config.max_position_embeddings)
        tokenizer_limit = int(getattr(self._tokenizer, "model_max_length", model_limit))
        if 0 < tokenizer_limit < 10**6:
            model_limit = min(model_limit, tokenizer_limit)
        return model_limit - 2

    def encode(self, sequences: list[str]) -> np.ndarray:
        """Return one mean-pooled embedding per sequence."""

        if not sequences:
            return np.zeros((0, 0), dtype=np.float32)
        self._ensure_loaded()
        torch = self._torch
        tokenizer = self._tokenizer
        model = self._model
        max_residues = self._max_residues()
        if max_residues < 1:
            raise ApiError(503, "DEPENDENCY_UNAVAILABLE", "ESM-2 model has no residue room")
        special_ids = [
            int(value)
            for value in {
                tokenizer.cls_token_id,
                tokenizer.eos_token_id,
                tokenizer.pad_token_id,
            }
            if value is not None
        ]
        vectors = []
        for sequence in sequences:
            pieces = [
                sequence[start : start + max_residues]
                for start in range(0, len(sequence), max_residues)
            ]
            summed = None
            weight = 0
            for start in range(0, len(pieces), self.batch_size):
                batch_pieces = pieces[start : start + self.batch_size]
                encoded = tokenizer(batch_pieces, return_tensors="pt", padding=True)
                with torch.no_grad():
                    hidden = model(**encoded).last_hidden_state
                keep = encoded["attention_mask"].bool().clone()
                for special in special_ids:
                    keep &= encoded["input_ids"].ne(int(special))
                weights = keep.unsqueeze(-1).to(hidden.dtype)
                pooled = (hidden * weights).sum(dim=1) / weights.sum(dim=1).clamp(min=1)
                for piece, vector in zip(batch_pieces, pooled.numpy()):
                    if summed is None:
                        summed = np.zeros(vector.shape[0], dtype=np.float64)
                    summed += vector.astype(np.float64) * len(piece)
                    weight += len(piece)
            vectors.append(summed / weight)
        return np.stack(vectors).astype(np.float32)


def _default_config_loader(path: Path) -> dict:
    from therapeutics.common import load_settings

    return load_settings(path)


def _default_toxicity_loader(path: Path):
    from therapeutics.toxicity import load_checkpoint

    return load_checkpoint(path)


def _default_dti_loader(path: Path):
    from therapeutics.dti import load_checkpoint

    return load_checkpoint(path)


def _default_screening_runner(settings: dict, force: bool = False) -> dict:
    from therapeutics.common import REPO_ROOT
    from therapeutics.screening import run_screening

    summary = run_screening(settings, force=force)
    csv_path = Path(str(summary.get("results_csv") or ""))
    if csv_path and not csv_path.is_absolute():
        csv_path = REPO_ROOT / csv_path
    results = []
    if csv_path.is_file():
        results = pd.read_csv(csv_path).to_dict(orient="records")
    summary["results"] = results
    return summary


class TherapeuticsService:
    """Load PPD-22 checkpoints lazily and run inference for the API endpoints."""

    def __init__(
        self,
        settings: Settings,
        embedder=None,
        config_loader=None,
        toxicity_loader=None,
        dti_loader=None,
        screening_runner=None,
    ):
        self.settings = settings
        self._embedder = embedder
        self._config_loader = config_loader or _default_config_loader
        self._toxicity_loader = toxicity_loader or _default_toxicity_loader
        self._dti_loader = dti_loader or _default_dti_loader
        self._screening_runner = screening_runner or _default_screening_runner
        self._config: dict | None = None
        self._toxicity: tuple[object, dict] | None = None
        self._dti: tuple[object, dict] | None = None
        self._model_lock = threading.Lock()
        self._screen_lock = threading.Lock()

    def config(self) -> dict:
        if self._config is None:
            try:
                self._config = self._config_loader(self.settings.therapeutics_config)
            except Exception as exc:  # noqa: BLE001
                raise ApiError(
                    503,
                    "DEPENDENCY_UNAVAILABLE",
                    f"Cannot load therapeutics config: {exc}",
                ) from exc
        return self._config

    def _get_embedder(self):
        if self._embedder is None:
            tox_cfg = self.config().get("toxicity") or {}
            model_name = str(tox_cfg.get("esm2_model") or DEFAULT_ESM2_MODEL)
            self._embedder = ESM2Embedder(model_name)
        return self._embedder

    def _load_checkpoint(self, name: str, loader, label: str):
        checkpoint = Path(self.settings.therapeutics_models_dir) / name / "checkpoint.pt"
        if not checkpoint.is_file():
            raise ApiError(
                503,
                "DEPENDENCY_UNAVAILABLE",
                f"{label} model not found at {checkpoint}; run 'python -m therapeutics {name}' first",
            )
        try:
            return loader(checkpoint)
        except Exception as exc:  # noqa: BLE001
            raise ApiError(
                503,
                "DEPENDENCY_UNAVAILABLE",
                f"Cannot load {label} model: {exc}",
            ) from exc

    def _toxicity_model(self) -> tuple[object, dict]:
        if self._toxicity is None:
            with self._model_lock:
                if self._toxicity is None:
                    self._toxicity = self._load_checkpoint(
                        "toxicity", self._toxicity_loader, "toxicity"
                    )
        return self._toxicity

    def _dti_model(self) -> tuple[object, dict]:
        if self._dti is None:
            with self._model_lock:
                if self._dti is None:
                    self._dti = self._load_checkpoint("dti", self._dti_loader, "DTI")
        return self._dti

    def predict_toxicity(self, sequence: str) -> dict:
        text = normalize_sequence(sequence, self.settings.max_sequence_length)
        model, meta = self._toxicity_model()
        from therapeutics.toxicity import predict_toxicity

        embedding = self._get_embedder().encode([text])
        try:
            probability = float(predict_toxicity(model, embedding)[0])
        except ApiError:
            raise
        except Exception as exc:  # noqa: BLE001
            raise ApiError(
                500, "INFERENCE_FAILED", f"Toxicity inference failed: {exc}"
            ) from exc
        threshold = float(meta.get("threshold", 0.5))
        is_toxic = probability >= threshold
        return {
            "sequence_length": len(text),
            "probability": round(probability, 6),
            "threshold": threshold,
            "is_toxic": is_toxic,
            "label": "toxic" if is_toxic else "non_toxic",
            "model_version": str(meta.get("model_version", "unknown")),
        }

    def predict_dti(self, smiles: str, sequence: str) -> dict:
        smi = normalize_smiles(smiles)
        text = normalize_sequence(sequence, self.settings.max_sequence_length)
        model, meta = self._dti_model()
        from therapeutics.dti import morgan_fingerprint, predict_pkd

        radius = int(meta.get("fp_radius", 2))
        bits = int(meta.get("fp_bits", 1024))
        try:
            fingerprint = morgan_fingerprint(smi, radius=radius, bits=bits)
        except ValueError as exc:
            raise ApiError(422, "INVALID_SMILES", str(exc)) from exc
        embedding = self._get_embedder().encode([text])
        try:
            pkd = float(predict_pkd(model, embedding, fingerprint[None, :])[0])
        except ApiError:
            raise
        except Exception as exc:  # noqa: BLE001
            raise ApiError(500, "INFERENCE_FAILED", f"DTI inference failed: {exc}") from exc
        threshold = float(meta.get("threshold", 7.0))
        return {
            "smiles": smi,
            "sequence_length": len(text),
            "pkd": round(pkd, 4),
            "active": pkd >= threshold,
            "threshold": threshold,
            "model_version": str(meta.get("model_version", "unknown")),
        }

    def screen_drugs(
        self,
        drugs: list[str] | None = None,
        limit: int | None = None,
        refresh: bool = False,
    ) -> dict:
        config = self.config()
        screening_cfg = dict(config.get("screening") or {})
        library = [str(name) for name in (screening_cfg.get("drugs") or [])]
        if not library:
            raise ApiError(
                503,
                "DEPENDENCY_UNAVAILABLE",
                "screening.drugs in therapeutics/config.yaml is empty",
            )
        if drugs is not None:
            requested = [str(name).strip() for name in drugs if str(name).strip()]
            if not requested:
                raise ApiError(422, "INVALID_REQUEST", "drugs must not be empty")
            if len(requested) > MAX_SCREEN_DRUGS:
                raise ApiError(
                    422,
                    "INVALID_REQUEST",
                    f"At most {MAX_SCREEN_DRUGS} drugs can be screened per request",
                )
            unknown = [name for name in requested if name not in library]
            if unknown:
                raise ApiError(
                    422,
                    "INVALID_REQUEST",
                    f"Unknown drug(s): {', '.join(unknown)}; available: {', '.join(library)}",
                )
            selected = requested
        else:
            selected = library
        if limit is not None:
            if int(limit) < 1:
                raise ApiError(422, "INVALID_REQUEST", "limit must be positive")
            selected = selected[: int(limit)]

        run_settings = dict(config)
        run_settings["screening"] = {**screening_cfg, "drugs": selected}
        try:
            from therapeutics.screening import ScreeningError
        except Exception as exc:  # noqa: BLE001
            raise ApiError(
                503, "DEPENDENCY_UNAVAILABLE", f"therapeutics package is not available: {exc}"
            ) from exc
        with self._screen_lock:
            try:
                summary = self._screening_runner(run_settings, force=bool(refresh))
            except ScreeningError as exc:
                raise ApiError(503, "DEPENDENCY_UNAVAILABLE", str(exc)[:500]) from exc
            except ValueError as exc:
                raise ApiError(422, "INVALID_REQUEST", str(exc)) from exc
        results = []
        for row in summary.get("results") or []:
            results.append(
                {
                    "rank": int(row.get("rank", 0)),
                    "drug_name": str(row.get("drug_name", "")),
                    "affinity_kcal_mol": float(row.get("affinity_kcal_mol", 0.0)),
                    "pose_file": str(row.get("pose_file", "")),
                }
            )
        results.sort(key=lambda item: item["rank"])
        return {
            "target_uniprot": str(
                summary.get("target_uniprot") or screening_cfg.get("target_uniprot") or ""
            ),
            "target_name": str(
                summary.get("target_name") or screening_cfg.get("target_name") or ""
            ),
            "box_center": [float(value) for value in (summary.get("box_center") or [])],
            "box_size": [float(value) for value in (summary.get("box_size") or [])],
            "n_drugs_requested": int(
                summary.get("n_drugs_requested", len(selected))
            ),
            "n_drugs_docked": int(summary.get("n_drugs_docked", len(results))),
            "failed": [
                {"drug": str(item.get("drug", "")), "error": str(item.get("error", ""))}
                for item in (summary.get("failed") or [])
            ],
            "duration_seconds": float(summary.get("duration_seconds", 0.0)),
            "results": results,
        }

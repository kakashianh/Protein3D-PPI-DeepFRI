"""HTTP client and form checks for the PPD-21 demo UI."""

from __future__ import annotations

import os
from typing import Any
from urllib.parse import quote

import requests

DEFAULT_API_BASE_URL = "http://127.0.0.1:8000"
DEFAULT_TIMEOUT = 10.0
UPLOAD_TIMEOUT = 120.0
SCREEN_TIMEOUT = 900.0
MAX_UPLOAD_BYTES = 5 * 1024 * 1024
THERAPEUTICS_DRUGS = (
    "gefitinib",
    "erlotinib",
    "lapatinib",
    "osimertinib",
    "afatinib",
    "dacomitinib",
    "aspirin",
    "ibuprofen",
    "metformin",
    "caffeine",
    "acetaminophen",
    "amoxicillin",
)
ALLOWED_EXTENSIONS = (".pdb", ".cif", ".mmcif")


class ApiClientError(Exception):
    """An API or connection failure with a stable code for the UI."""

    def __init__(self, code: str, message: str, status: int | None = None):
        super().__init__(message)
        self.code = str(code)
        self.message = str(message)
        self.status = status

    def __str__(self) -> str:
        return f"{self.code}: {self.message}"


def validate_uniprot_id(uniprot_id: str | None) -> str | None:
    """Return a message when the UniProt ID input is empty."""

    if not (uniprot_id or "").strip():
        return "Cần nhập UniProt ID."
    return None


def validate_sequence(sequence: str | None) -> str | None:
    """Return a message when the protein sequence input is empty."""

    if not (sequence or "").strip():
        return "Cần nhập chuỗi protein."
    return None


def validate_smiles_input(smiles: str | None) -> str | None:
    """Return a message when the SMILES input is empty."""

    if not (smiles or "").strip():
        return "Cần nhập SMILES."
    return None


def validate_structure_upload(
    filename: str | None,
    content: bytes | None,
    store: bool = False,
    uniprot_id: str | None = None,
    max_upload_bytes: int = MAX_UPLOAD_BYTES,
) -> str | None:
    """Return a message when the structure upload form is invalid."""

    name = (filename or "").strip()
    if not name:
        return "Chưa chọn file cấu trúc."
    if not name.lower().endswith(ALLOWED_EXTENSIONS):
        return "Chỉ nhận file .pdb, .cif hoặc .mmcif."
    if not content:
        return "File cấu trúc rỗng."
    if len(content) > max_upload_bytes:
        limit_mb = max_upload_bytes // (1024 * 1024)
        return f"File lớn hơn {limit_mb} MB."
    if store and not (uniprot_id or "").strip():
        return "Cần nhập uniprot_id khi chọn store=true."
    return None


class ApiClient:
    """Small client for the 5 PPD-20 endpoints used by the demo UI."""

    def __init__(
        self,
        base_url: str | None = None,
        timeout: float = DEFAULT_TIMEOUT,
        upload_timeout: float = UPLOAD_TIMEOUT,
        screen_timeout: float = SCREEN_TIMEOUT,
        session: requests.Session | None = None,
    ):
        resolved = base_url or os.environ.get("API_BASE_URL") or DEFAULT_API_BASE_URL
        self.base_url = str(resolved).rstrip("/")
        self.timeout = float(timeout)
        self.upload_timeout = float(upload_timeout)
        self.screen_timeout = float(screen_timeout)
        self._session = session or requests.Session()

    def _request(
        self,
        method: str,
        path: str,
        *,
        timeout: float | None = None,
        allow_statuses: tuple[int, ...] = (),
        **kwargs: Any,
    ) -> dict[str, Any]:
        url = f"{self.base_url}{path}"
        try:
            response = self._session.request(
                method, url, timeout=timeout or self.timeout, **kwargs
            )
        except requests.RequestException as exc:
            raise ApiClientError(
                "API_UNAVAILABLE",
                f"Không kết nối được API tại {self.base_url}: {exc}. "
                "Kiểm tra /health hoặc docker compose --profile api ps.",
                None,
            ) from exc

        payload: Any = None
        try:
            payload = response.json()
        except ValueError:
            payload = None

        if response.status_code >= 400 and response.status_code not in allow_statuses:
            error = payload.get("error") if isinstance(payload, dict) else None
            if isinstance(error, dict):
                raise ApiClientError(
                    str(error.get("code") or f"HTTP_{response.status_code}"),
                    str(error.get("message") or "API error"),
                    response.status_code,
                )
            detail = (getattr(response, "text", "") or "").strip()
            raise ApiClientError(
                f"HTTP_{response.status_code}",
                (detail or f"HTTP {response.status_code}")[:500],
                response.status_code,
            )

        if not isinstance(payload, dict):
            raise ApiClientError(
                "INVALID_RESPONSE",
                "API trả về dữ liệu không phải JSON hợp lệ.",
                response.status_code,
            )
        return payload

    def health(self) -> dict[str, Any]:
        """Call GET /health; a 503 body is returned so the UI can show its status."""

        return self._request("GET", "/health", allow_statuses=(503,))

    def predict(self, uniprot_id: str, top_k: int = 10) -> dict[str, Any]:
        """Call POST /predict by UniProt ID."""

        return self._request(
            "POST",
            "/predict",
            json={"uniprot_id": str(uniprot_id or "").strip(), "top_k": int(top_k)},
        )

    def predict_structure(
        self,
        filename: str,
        content: bytes | str | None,
        top_k: int = 10,
        store: bool = False,
        uniprot_id: str | None = None,
    ) -> dict[str, Any]:
        """Call POST /predict/structure with a multipart file upload."""

        if isinstance(content, str):
            content = content.encode("utf-8")
        data = {"top_k": str(int(top_k)), "store": "true" if store else "false"}
        uid = (uniprot_id or "").strip()
        if uid:
            data["uniprot_id"] = uid
        return self._request(
            "POST",
            "/predict/structure",
            data=data,
            files={"file": (filename, content or b"")},
            timeout=self.upload_timeout,
        )

    def neighbors(
        self, uniprot_id: str, hops: int = 1, limit: int = 20
    ) -> dict[str, Any]:
        """Call GET /protein/{uniprot_id}/neighbors."""

        uid = quote(str(uniprot_id or "").strip(), safe="")
        return self._request(
            "GET",
            f"/protein/{uid}/neighbors",
            params={"hops": int(hops), "limit": int(limit)},
        )

    def cluster(self, uniprot_id: str) -> dict[str, Any]:
        """Call GET /protein/{uniprot_id}/cluster."""

        uid = quote(str(uniprot_id or "").strip(), safe="")
        return self._request("GET", f"/protein/{uid}/cluster")

    def predict_toxicity(self, sequence: str) -> dict[str, Any]:
        """Call POST /predict/toxicity with a protein sequence."""

        return self._request(
            "POST",
            "/predict/toxicity",
            json={"sequence": str(sequence or "").strip()},
        )

    def predict_dti(self, smiles: str, sequence: str) -> dict[str, Any]:
        """Call POST /predict/dti with a drug SMILES and a protein sequence."""

        return self._request(
            "POST",
            "/predict/dti",
            json={
                "smiles": str(smiles or "").strip(),
                "sequence": str(sequence or "").strip(),
            },
        )

    def screen_drugs(
        self,
        drugs: list[str] | None = None,
        limit: int | None = None,
        refresh: bool = False,
    ) -> dict[str, Any]:
        """Call POST /drugs/screen; docking can take minutes per drug."""

        payload: dict[str, Any] = {"refresh": bool(refresh)}
        if drugs:
            payload["drugs"] = [str(name) for name in drugs]
        if limit is not None:
            payload["limit"] = int(limit)
        return self._request(
            "POST",
            "/drugs/screen",
            json=payload,
            timeout=self.screen_timeout,
        )

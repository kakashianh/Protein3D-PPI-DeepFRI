"""Error type and the shared error response contract of the PPD-20 API."""

from __future__ import annotations


class ApiError(Exception):
    """An expected API failure with an HTTP status and a stable error code."""

    def __init__(self, status_code: int, code: str, message: str):
        super().__init__(message)
        self.status_code = int(status_code)
        self.code = str(code)
        self.message = str(message)

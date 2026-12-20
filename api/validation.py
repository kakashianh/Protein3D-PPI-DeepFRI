"""Input validation shared by routers and services."""

from __future__ import annotations

import re

from .errors import ApiError

UNIPROT_PATTERN = re.compile(r"^[A-Za-z0-9]{6,10}$")


def normalize_uniprot_id(value: object) -> str:
    """Upper-case and validate a UniProt accession (6 to 10 letters/digits)."""

    text = str(value or "").strip().upper()
    if not UNIPROT_PATTERN.fullmatch(text):
        raise ApiError(
            422,
            "INVALID_UNIPROT_ID",
            f"Invalid UniProt ID {value!r}; use 6 to 10 letters or digits",
        )
    return text

"""PostgreSQL repository for the ``protein_records`` table."""

from __future__ import annotations

import threading
from pathlib import Path

import psycopg

MIGRATION_PATH = Path(__file__).resolve().parent.parent / "migrations" / "001_protein_records.sql"


class ProteinRepository:
    """Thread-safe access to ``protein_records``.

    One connection is shared and guarded by a lock. The crawler workload is
    small (a few writes per protein), so this is enough for PPD-5.
    """

    def __init__(self, dsn: str) -> None:
        self._conn = psycopg.connect(dsn, autocommit=True)
        self._lock = threading.Lock()

    def close(self) -> None:
        self._conn.close()

    def __enter__(self) -> "ProteinRepository":
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()

    def init_schema(self) -> None:
        sql = MIGRATION_PATH.read_text(encoding="utf-8")
        with self._lock:
            with self._conn.cursor() as cur:
                cur.execute(sql)

    def get(self, uniprot_id: str) -> dict | None:
        with self._lock:
            with self._conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT uniprot_id, source, source_id, source_version, file_path,
                           file_sha256, status, attempts, error, downloaded_at, updated_at
                    FROM protein_records
                    WHERE uniprot_id = %s
                    """,
                    (uniprot_id,),
                )
                row = cur.fetchone()
                if row is None:
                    return None
                columns = [desc[0] for desc in cur.description]
        return dict(zip(columns, row))

    def mark_downloaded(
        self,
        uniprot_id: str,
        source: str,
        source_id: str,
        source_version: str,
        file_path: str,
        file_sha256: str,
    ) -> None:
        with self._lock:
            with self._conn.cursor() as cur:
                cur.execute(
                    """
                    INSERT INTO protein_records (
                        uniprot_id, source, source_id, source_version, file_path,
                        file_sha256, status, attempts, error, downloaded_at, updated_at
                    )
                    VALUES (%s, %s, %s, %s, %s, %s, 'downloaded', 1, NULL, now(), now())
                    ON CONFLICT (uniprot_id) DO UPDATE SET
                        source = EXCLUDED.source,
                        source_id = EXCLUDED.source_id,
                        source_version = EXCLUDED.source_version,
                        file_path = EXCLUDED.file_path,
                        file_sha256 = EXCLUDED.file_sha256,
                        status = 'downloaded',
                        attempts = protein_records.attempts + 1,
                        error = NULL,
                        downloaded_at = now(),
                        updated_at = now()
                    """,
                    (uniprot_id, source, source_id, source_version, file_path, file_sha256),
                )

    def mark_failed(self, uniprot_id: str, error: str) -> None:
        with self._lock:
            with self._conn.cursor() as cur:
                cur.execute(
                    """
                    INSERT INTO protein_records (
                        uniprot_id, status, attempts, error, updated_at
                    )
                    VALUES (%s, 'failed', 1, %s, now())
                    ON CONFLICT (uniprot_id) DO UPDATE SET
                        status = 'failed',
                        attempts = protein_records.attempts + 1,
                        error = EXCLUDED.error,
                        updated_at = now()
                    """,
                    (uniprot_id, error[:2000]),
                )

    def list_ids_by_status(self, status: str) -> list[str]:
        with self._lock:
            with self._conn.cursor() as cur:
                cur.execute(
                    "SELECT uniprot_id FROM protein_records WHERE status = %s ORDER BY uniprot_id",
                    (status,),
                )
                return [row[0] for row in cur.fetchall()]

    def counts(self) -> dict[str, int]:
        with self._lock:
            with self._conn.cursor() as cur:
                cur.execute("SELECT status, count(*) FROM protein_records GROUP BY status")
                return {status: count for status, count in cur.fetchall()}


class InMemoryRepository:
    """Same interface as ProteinRepository, for dry runs and tests."""

    def __init__(self) -> None:
        self.records: dict[str, dict] = {}
        self._lock = threading.Lock()

    def init_schema(self) -> None:
        return None

    def close(self) -> None:
        return None

    def get(self, uniprot_id: str) -> dict | None:
        with self._lock:
            record = self.records.get(uniprot_id)
            return dict(record) if record else None

    def mark_downloaded(
        self,
        uniprot_id: str,
        source: str,
        source_id: str,
        source_version: str,
        file_path: str,
        file_sha256: str,
    ) -> None:
        with self._lock:
            previous = self.records.get(uniprot_id, {})
            self.records[uniprot_id] = {
                "uniprot_id": uniprot_id,
                "source": source,
                "source_id": source_id,
                "source_version": source_version,
                "file_path": file_path,
                "file_sha256": file_sha256,
                "status": "downloaded",
                "attempts": int(previous.get("attempts", 0)) + 1,
                "error": None,
            }

    def mark_failed(self, uniprot_id: str, error: str) -> None:
        with self._lock:
            previous = self.records.get(uniprot_id, {})
            self.records[uniprot_id] = {
                **previous,
                "uniprot_id": uniprot_id,
                "status": "failed",
                "attempts": int(previous.get("attempts", 0)) + 1,
                "error": error,
            }

    def list_ids_by_status(self, status: str) -> list[str]:
        with self._lock:
            return sorted(
                uid for uid, record in self.records.items() if record.get("status") == status
            )

    def counts(self) -> dict[str, int]:
        with self._lock:
            counts: dict[str, int] = {}
            for record in self.records.values():
                status = str(record.get("status"))
                counts[status] = counts.get(status, 0) + 1
            return counts

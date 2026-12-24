"""Small SQLite persistence layer for discovered runs and download state."""

from __future__ import annotations

import json
import os
import sqlite3
import threading
import time
import uuid
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Iterable, Iterator

_CLAIM_LOCK = threading.Lock()
_ACTIVE_CLAIM_TOKENS: set[str] = set()


class RunDatabase:
    def __init__(self, path: str | Path) -> None:
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with self._connect() as connection:
            connection.executescript(
                """
                CREATE TABLE IF NOT EXISTS runs (
                    run_accession TEXT PRIMARY KEY,
                    metadata_json TEXT NOT NULL,
                    updated_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
                );
                CREATE TABLE IF NOT EXISTS downloads (
                    run_accession TEXT PRIMARY KEY,
                    status TEXT NOT NULL,
                    paths_json TEXT NOT NULL DEFAULT '[]',
                    checksums_json TEXT NOT NULL DEFAULT '[]',
                    download_source TEXT NOT NULL DEFAULT '',
                    error TEXT NOT NULL DEFAULT '',
                    updated_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
                );
                CREATE TABLE IF NOT EXISTS search_cache (
                    cache_key TEXT PRIMARY KEY,
                    records_json TEXT NOT NULL,
                    cached_at REAL NOT NULL
                );
                CREATE TABLE IF NOT EXISTS run_status_events (
                    event_id INTEGER PRIMARY KEY,
                    run_accession TEXT NOT NULL,
                    status TEXT NOT NULL,
                    details_json TEXT NOT NULL DEFAULT '{}',
                    created_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
                );
                CREATE TABLE IF NOT EXISTS search_history (
                    search_id TEXT PRIMARY KEY,
                    query_json TEXT NOT NULL,
                    created_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP,
                    record_count INTEGER NOT NULL DEFAULT 0
                );
                CREATE TABLE IF NOT EXISTS search_history_runs (
                    search_id TEXT NOT NULL REFERENCES search_history(search_id),
                    run_accession TEXT NOT NULL,
                    included INTEGER NOT NULL,
                    exclusion_reason TEXT NOT NULL DEFAULT '',
                    metadata_json TEXT NOT NULL,
                    PRIMARY KEY(search_id, run_accession)
                );
                CREATE TABLE IF NOT EXISTS discovery_searches (
                    search_id TEXT PRIMARY KEY,
                    cache_key TEXT NOT NULL,
                    query_json TEXT NOT NULL,
                    status TEXT NOT NULL,
                    error TEXT NOT NULL DEFAULT '',
                    created_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP,
                    updated_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
                );
                CREATE TABLE IF NOT EXISTS discovery_provider_checkpoints (
                    search_id TEXT NOT NULL REFERENCES discovery_searches(search_id),
                    provider TEXT NOT NULL,
                    search_params_json TEXT NOT NULL DEFAULT '{}',
                    cursor_json TEXT NOT NULL DEFAULT '{}',
                    records_retrieved INTEGER NOT NULL DEFAULT 0,
                    records_processed INTEGER NOT NULL DEFAULT 0,
                    last_successful_page INTEGER NOT NULL DEFAULT -1,
                    status TEXT NOT NULL DEFAULT 'PENDING',
                    error TEXT NOT NULL DEFAULT '',
                    updated_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP,
                    PRIMARY KEY(search_id, provider)
                );
                CREATE TABLE IF NOT EXISTS discovery_provider_pages (
                    search_id TEXT NOT NULL,
                    provider TEXT NOT NULL,
                    page_number INTEGER NOT NULL,
                    record_count INTEGER NOT NULL,
                    cursor_json TEXT NOT NULL DEFAULT '{}',
                    committed_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP,
                    PRIMARY KEY(search_id, provider, page_number),
                    FOREIGN KEY(search_id, provider)
                        REFERENCES discovery_provider_checkpoints(search_id, provider)
                );
                CREATE TABLE IF NOT EXISTS discovery_provider_attempts (
                    attempt_id TEXT PRIMARY KEY,
                    search_id TEXT NOT NULL,
                    provider TEXT NOT NULL,
                    attempt_number INTEGER NOT NULL,
                    status TEXT NOT NULL DEFAULT 'RUNNING',
                    search_params_json TEXT NOT NULL DEFAULT '{}',
                    started_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP,
                    finished_at TEXT,
                    UNIQUE(search_id, provider, attempt_number),
                    FOREIGN KEY(search_id, provider)
                        REFERENCES discovery_provider_checkpoints(search_id, provider)
                );
                CREATE UNIQUE INDEX IF NOT EXISTS idx_discovery_one_active_attempt
                    ON discovery_provider_attempts(search_id, provider)
                    WHERE status IN ('PENDING', 'RUNNING', 'ACTIVE');

                CREATE TABLE IF NOT EXISTS ncbi_biosamples (
                    attempt_id TEXT NOT NULL
                        REFERENCES discovery_provider_attempts(attempt_id)
                        ON DELETE CASCADE,
                    biosample_uid TEXT NOT NULL,
                    biosample_accession TEXT NOT NULL DEFAULT '',
                    status TEXT NOT NULL DEFAULT 'DISCOVERED',
                    metadata_json TEXT NOT NULL DEFAULT '{}',
                    updated_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP,
                    PRIMARY KEY(attempt_id, biosample_uid)
                );

                CREATE TABLE IF NOT EXISTS ncbi_biosample_runs (
                    attempt_id TEXT NOT NULL,
                    biosample_uid TEXT NOT NULL,
                    sra_uid TEXT NOT NULL,
                    run_accession TEXT NOT NULL DEFAULT '',
                    metadata_json TEXT NOT NULL DEFAULT '{}',
                    updated_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP,
                    PRIMARY KEY(attempt_id, biosample_uid, sra_uid),
                    FOREIGN KEY(attempt_id, biosample_uid)
                        REFERENCES ncbi_biosamples(attempt_id, biosample_uid)
                        ON DELETE CASCADE
                );

                CREATE TABLE IF NOT EXISTS ncbi_sra_uids (
                    attempt_id TEXT NOT NULL
                        REFERENCES discovery_provider_attempts(attempt_id)
                        ON DELETE CASCADE,
                    sra_uid TEXT NOT NULL,
                    biosample_uid TEXT,
                    status TEXT NOT NULL DEFAULT 'DISCOVERED',
                    metadata_json TEXT NOT NULL DEFAULT '{}',
                    updated_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP,
                    PRIMARY KEY(attempt_id, sra_uid)
                );

                CREATE INDEX IF NOT EXISTS idx_ncbi_sra_uids_biosample
                    ON ncbi_sra_uids(attempt_id, biosample_uid);

                CREATE INDEX IF NOT EXISTS idx_ncbi_sra_uids_status
                    ON ncbi_sra_uids(attempt_id, status);

                CREATE INDEX IF NOT EXISTS idx_ncbi_biosamples_accession
                    ON ncbi_biosamples(attempt_id, biosample_accession);
                CREATE INDEX IF NOT EXISTS idx_ncbi_biosample_runs_sra
                    ON ncbi_biosample_runs(attempt_id, sra_uid);
                CREATE INDEX IF NOT EXISTS idx_ncbi_biosample_runs_accession
                    ON ncbi_biosample_runs(attempt_id, run_accession);

                CREATE TABLE IF NOT EXISTS discovery_attempt_pages (
                    attempt_id TEXT NOT NULL
                        REFERENCES discovery_provider_attempts(attempt_id),
                    page_number INTEGER NOT NULL,
                    record_count INTEGER NOT NULL,
                    cursor_json TEXT NOT NULL DEFAULT '{}',
                    committed_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP,
                    PRIMARY KEY(attempt_id, page_number)
                );

                CREATE TABLE IF NOT EXISTS discovery_attempt_records (
                    attempt_id TEXT NOT NULL
                        REFERENCES discovery_provider_attempts(attempt_id),
                    run_accession TEXT NOT NULL,
                    created_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP,
                    PRIMARY KEY(attempt_id, run_accession)
                );

                CREATE INDEX IF NOT EXISTS idx_discovery_attempt_pages
                    ON discovery_attempt_pages(attempt_id, page_number);
                CREATE INDEX IF NOT EXISTS idx_discovery_attempt_records
                    ON discovery_attempt_records(attempt_id, run_accession);

                CREATE TABLE IF NOT EXISTS discovery_records (
                    search_id TEXT NOT NULL REFERENCES discovery_searches(search_id),
                    run_accession TEXT NOT NULL,
                    provider TEXT NOT NULL,
                    metadata_json TEXT NOT NULL,
                    metadata_enriched INTEGER NOT NULL DEFAULT 0,
                    created_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP,
                    updated_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP,
                    PRIMARY KEY(search_id, run_accession, provider)
                );
                CREATE TABLE IF NOT EXISTS canonical_runs (
                    canonical_accession TEXT PRIMARY KEY,
                    biosample_accession TEXT NOT NULL DEFAULT '',
                    metadata_json TEXT NOT NULL,
                    updated_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
                );
                CREATE TABLE IF NOT EXISTS repository_accessions (
                    repository TEXT NOT NULL,
                    accession TEXT NOT NULL,
                    canonical_accession TEXT NOT NULL,
                    PRIMARY KEY(repository, accession)
                );
                CREATE TABLE IF NOT EXISTS potential_run_duplicates (
                    accession_a TEXT NOT NULL,
                    accession_b TEXT NOT NULL,
                    biosample_accession TEXT NOT NULL,
                    PRIMARY KEY(accession_a, accession_b)
                );
                CREATE TABLE IF NOT EXISTS physical_files (
                    file_key TEXT PRIMARY KEY,
                    source_url TEXT NOT NULL,
                    path TEXT NOT NULL DEFAULT '',
                    checksum TEXT NOT NULL DEFAULT '',
                    expected_size INTEGER,
                    status TEXT NOT NULL,
                    updated_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
                );
                CREATE TABLE IF NOT EXISTS run_files (
                    run_accession TEXT NOT NULL,
                    file_key TEXT NOT NULL,
                    file_role TEXT NOT NULL DEFAULT '',
                    PRIMARY KEY(run_accession, file_key)
                );
                CREATE INDEX IF NOT EXISTS idx_search_history_created
                    ON search_history(created_at);
                CREATE INDEX IF NOT EXISTS idx_search_history_runs_accession
                    ON search_history_runs(run_accession);
                CREATE INDEX IF NOT EXISTS idx_discovery_searches_cache_status
                    ON discovery_searches(cache_key, status, updated_at);
                CREATE INDEX IF NOT EXISTS idx_discovery_records_accession
                    ON discovery_records(search_id, run_accession);
                CREATE INDEX IF NOT EXISTS idx_discovery_provider_status
                    ON discovery_provider_checkpoints(search_id, status);
                CREATE INDEX IF NOT EXISTS idx_discovery_provider_pages
                    ON discovery_provider_pages(search_id, provider, page_number);
                CREATE INDEX IF NOT EXISTS idx_canonical_biosample
                    ON canonical_runs(biosample_accession);
                CREATE INDEX IF NOT EXISTS idx_repository_accession
                    ON repository_accessions(accession);
                CREATE INDEX IF NOT EXISTS idx_run_files_key
                    ON run_files(file_key);
                CREATE INDEX IF NOT EXISTS idx_runs_updated_at
                    ON runs(updated_at);
                CREATE INDEX IF NOT EXISTS idx_downloads_status
                    ON downloads(status);
                CREATE INDEX IF NOT EXISTS idx_run_status_accession_time
                    ON run_status_events(run_accession, created_at);
                """
            )
            download_columns = {
                row["name"] for row in connection.execute("PRAGMA table_info(downloads)")
            }
            if "checksums_json" not in download_columns:
                connection.execute(
                    "ALTER TABLE downloads ADD COLUMN checksums_json TEXT NOT NULL DEFAULT '[]'"
                )
            if "download_source" not in download_columns:
                connection.execute(
                    "ALTER TABLE downloads ADD COLUMN download_source TEXT NOT NULL DEFAULT ''"
                )
            physical_file_columns = {
                row["name"] for row in connection.execute("PRAGMA table_info(physical_files)")
            }
            if "claim_token" not in physical_file_columns:
                connection.execute(
                    "ALTER TABLE physical_files ADD COLUMN claim_token TEXT NOT NULL DEFAULT ''"
                )
            connection.execute(
                """INSERT OR IGNORE INTO discovery_provider_pages(
                       search_id, provider, page_number, record_count, cursor_json
                   )
                   SELECT checkpoint.search_id, checkpoint.provider,
                          checkpoint.last_successful_page,
                          checkpoint.records_retrieved, checkpoint.cursor_json
                   FROM discovery_provider_checkpoints AS checkpoint
                   WHERE checkpoint.last_successful_page >= 0
                     AND NOT EXISTS (
                         SELECT 1 FROM discovery_provider_pages AS page
                         WHERE page.search_id=checkpoint.search_id
                           AND page.provider=checkpoint.provider
                     )"""
            )

            checkpoint_columns = {
                row["name"]
                for row in connection.execute(
                    "PRAGMA table_info(discovery_provider_checkpoints)"
                )
            }
            if "active_attempt_id" not in checkpoint_columns:
                connection.execute(
                    "ALTER TABLE discovery_provider_checkpoints "
                    "ADD COLUMN active_attempt_id TEXT"
                )

            # Preserve existing NCBI discovery history as a legacy attempt.
            # This migration is idempotent and never deletes or rewrites
            # discovery_provider_pages or discovery_records.
            legacy_checkpoints = connection.execute(
                """SELECT search_id, provider, status, search_params_json,
                          active_attempt_id
                   FROM discovery_provider_checkpoints
                   WHERE provider='NCBI' AND active_attempt_id IS NULL"""
            ).fetchall()

            for checkpoint in legacy_checkpoints:
                search_id = checkpoint["search_id"]
                provider = checkpoint["provider"]
                attempt_id = uuid.uuid4().hex

                attempt_number = connection.execute(
                    """SELECT COALESCE(MAX(attempt_number), 0) + 1
                       FROM discovery_provider_attempts
                       WHERE search_id=? AND provider=?""",
                    (search_id, provider),
                ).fetchone()[0]

                connection.execute(
                    """INSERT INTO discovery_provider_attempts(
                           attempt_id, search_id, provider, attempt_number,
                           status, search_params_json
                       ) VALUES (?, ?, ?, ?, ?, ?)""",
                    (
                        attempt_id,
                        search_id,
                        provider,
                        attempt_number,
                        checkpoint["status"],
                        checkpoint["search_params_json"],
                    ),
                )

                connection.execute(
                    """INSERT OR IGNORE INTO discovery_attempt_pages(
                           attempt_id, page_number, record_count, cursor_json,
                           committed_at
                       )
                       SELECT ?, page_number, record_count, cursor_json,
                              committed_at
                       FROM discovery_provider_pages
                       WHERE search_id=? AND provider=?""",
                    (attempt_id, search_id, provider),
                )

                connection.execute(
                    """INSERT OR IGNORE INTO discovery_attempt_records(
                           attempt_id, run_accession
                       )
                       SELECT ?, run_accession
                       FROM discovery_records
                       WHERE search_id=? AND provider=?""",
                    (attempt_id, search_id, provider),
                )

                connection.execute(
                    """UPDATE discovery_provider_checkpoints
                       SET active_attempt_id=?
                       WHERE search_id=? AND provider=?
                         AND active_attempt_id IS NULL""",
                    (attempt_id, search_id, provider),
                )

    def save_search(
        self,
        query: dict[str, Any],
        records: list[dict[str, Any]],
        excluded: list[dict[str, Any]] | None = None,
        search_id: str | None = None,
    ) -> str:
        search_id = search_id or uuid.uuid4().hex[:12]
        excluded_by_accession = {
            str(row["run_accession"]): row for row in excluded or []
        }
        with self._connect() as connection:
            connection.execute(
                """INSERT INTO search_history(search_id, query_json, record_count)
                   VALUES (?, ?, ?)""",
                (search_id, json.dumps(query, default=str), len(records)),
            )
            connection.executemany(
                """INSERT INTO search_history_runs(
                       search_id, run_accession, included, exclusion_reason, metadata_json
                   ) VALUES (?, ?, ?, ?, ?)""",
                (
                    (
                        search_id,
                        str(row["run_accession"]),
                        1,
                        "",
                        json.dumps(row, default=str),
                    )
                    for row in records
                ),
            )
            connection.executemany(
                """INSERT INTO search_history_runs(
                       search_id, run_accession, included, exclusion_reason, metadata_json
                   ) VALUES (?, ?, ?, ?, ?)""",
                (
                    (
                        search_id,
                        str(row["run_accession"]),
                        0,
                        str(row.get("search_exclusion_reason", "")),
                        json.dumps(row, default=str),
                    )
                    for row in excluded_by_accession.values()
                ),
            )
        return search_id

    def get_search(self, search_id: str) -> dict[str, Any] | None:
        with self._connect() as connection:
            search = connection.execute(
                """SELECT search_id, query_json, created_at, record_count
                   FROM search_history WHERE search_id=?""",
                (search_id,),
            ).fetchone()
            if search is None:
                return None
            rows = connection.execute(
                """SELECT included, metadata_json FROM search_history_runs
                   WHERE search_id=? ORDER BY run_accession""",
                (search_id,),
            ).fetchall()
        return {
            "search_id": search["search_id"],
            "query": json.loads(search["query_json"]),
            "created_at": search["created_at"],
            "record_count": search["record_count"],
            "records": [
                json.loads(row["metadata_json"]) for row in rows if row["included"]
            ],
            "excluded": [
                json.loads(row["metadata_json"]) for row in rows if not row["included"]
            ],
        }

    def list_searches(self, limit: int = 50) -> list[dict[str, Any]]:
        with self._connect() as connection:
            rows = connection.execute(
                """SELECT search_id, query_json, created_at, record_count
                   FROM search_history ORDER BY created_at DESC, rowid DESC LIMIT ?""",
                (limit,),
            ).fetchall()
        return [
            {
                "search_id": row["search_id"],
                "query": json.loads(row["query_json"]),
                "created_at": row["created_at"],
                "record_count": row["record_count"],
            }
            for row in rows
        ]

    def get_latest_search(self) -> dict[str, Any] | None:
        searches = self.list_searches(limit=1)
        if not searches:
            return None
        return self.get_search(searches[0]["search_id"])

    def update_search_run_metadata(
        self, search_id: str, records: list[dict[str, Any]]
    ) -> None:
        if not records:
            return
        with self._connect() as connection:
            connection.executemany(
                """UPDATE search_history_runs
                   SET metadata_json=?
                   WHERE search_id=? AND run_accession=? AND included=1""",
                [
                    (
                        json.dumps(row, default=str),
                        search_id,
                        str(row.get("run_accession", "")),
                    )
                    for row in records
                    if row.get("run_accession")
                ],
            )

    def get_all_downloads(self) -> list[dict[str, Any]]:
        with self._connect() as connection:
            rows = connection.execute(
                """SELECT run_accession, status, paths_json, checksums_json, error,
                          updated_at FROM downloads ORDER BY updated_at DESC"""
            ).fetchall()
        return [
            {
                "run_accession": row["run_accession"],
                "status": row["status"],
                "paths": json.loads(row["paths_json"]),
                "checksums": json.loads(row["checksums_json"]),
                "error": row["error"],
                "updated_at": row["updated_at"],
            }
            for row in rows
        ]

    def record_statuses(
        self, events: Iterable[tuple[str, str, dict[str, Any] | None]]
    ) -> None:
        allowed = {
            "DISCOVERED",
            "METADATA_RETRIEVED",
            "FASTQ_AVAILABLE",
            "DOWNLOADING",
            "DOWNLOADED",
            "VALIDATED",
            "FAILED",
            "EXCLUDED",
        }
        def serialized_events():
            for accession, status, details in events:
                if status not in allowed:
                    raise ValueError(f"Unsupported run status: {status}")
                yield accession, status, json.dumps(details or {}, default=str)

        with self._connect() as connection:
            connection.executemany(
                """
                INSERT INTO run_status_events(run_accession, status, details_json)
                VALUES (?, ?, ?)
                """,
                serialized_events(),
            )

    def get_status_history(self, accession: str) -> list[dict[str, Any]]:
        with self._connect() as connection:
            rows = connection.execute(
                """SELECT status, details_json, created_at
                   FROM run_status_events
                   WHERE run_accession=?
                   ORDER BY event_id""",
                (accession,),
            ).fetchall()
        return [
            {
                "status": row["status"],
                "details": json.loads(row["details_json"]),
                "created_at": row["created_at"],
            }
            for row in rows
        ]

    @contextmanager
    def _connect(self) -> Iterator[sqlite3.Connection]:
        connection = sqlite3.connect(self.path, timeout=120)
        connection.row_factory = sqlite3.Row
        connection.execute("PRAGMA foreign_keys = ON")
        connection.execute("PRAGMA busy_timeout = 120000")
        # Many download threads write status at once. WAL lets readers and one writer overlap and makes commits
        # cheap, so a slow disk (large downloads in progress) no longer stalls writers past the busy timeout.
        # The mode is stored in the file; if it cannot be switched right now the database simply stays as it is.
        try:
            connection.execute("PRAGMA journal_mode = WAL")
            connection.execute("PRAGMA synchronous = NORMAL")
        except sqlite3.OperationalError:
            pass
        try:
            yield connection
            connection.commit()
        except Exception:
            connection.rollback()
            raise
        finally:
            connection.close()

    def upsert_runs(self, records: list[dict[str, Any]]) -> None:
        with self._connect() as connection:
            connection.executemany(
                """
                INSERT INTO runs(run_accession, metadata_json, updated_at)
                VALUES (?, ?, CURRENT_TIMESTAMP)
                ON CONFLICT(run_accession) DO UPDATE SET
                    metadata_json=excluded.metadata_json,
                    updated_at=CURRENT_TIMESTAMP
                """,
                (
                    (str(record["run_accession"]), json.dumps(record, default=str))
                    for record in records
                ),
            )
            for record in records:
                accession = str(record["run_accession"])
                biosample = str(record.get("biosample_accession") or "")
                connection.execute(
                    """INSERT INTO canonical_runs(
                           canonical_accession, biosample_accession, metadata_json, updated_at
                       ) VALUES (?, ?, ?, CURRENT_TIMESTAMP)
                       ON CONFLICT(canonical_accession) DO UPDATE SET
                           biosample_accession=excluded.biosample_accession,
                           metadata_json=excluded.metadata_json,
                           updated_at=CURRENT_TIMESTAMP""",
                    (accession, biosample, json.dumps(record, default=str)),
                )
                sources = record.get("source_databases") or record.get("source_database", "")
                if isinstance(sources, str):
                    sources = [value.strip() for value in sources.split(";")]
                normalized_sources = {
                    str(value).upper() for value in sources if str(value).strip()
                }
                if "BOTH" in normalized_sources:
                    normalized_sources.update({"ENA", "NCBI"})
                for source in normalized_sources & {"ENA", "NCBI"}:
                    connection.execute(
                        """INSERT INTO repository_accessions(
                               repository, accession, canonical_accession
                           ) VALUES (?, ?, ?)
                           ON CONFLICT(repository, accession) DO UPDATE SET
                               canonical_accession=excluded.canonical_accession""",
                        (source, accession, accession),
                    )
                if biosample:
                    others = connection.execute(
                        """SELECT canonical_accession FROM canonical_runs
                           WHERE biosample_accession=? AND canonical_accession != ?""",
                        (biosample, accession),
                    ).fetchall()
                    for other in others:
                        first, second = sorted((accession, other["canonical_accession"]))
                        connection.execute(
                            """INSERT OR IGNORE INTO potential_run_duplicates(
                                   accession_a, accession_b, biosample_accession
                               ) VALUES (?, ?, ?)""",
                            (first, second, biosample),
                        )

    def get_potential_duplicates(self) -> list[dict[str, str]]:
        with self._connect() as connection:
            rows = connection.execute(
                """SELECT accession_a, accession_b, biosample_accession
                   FROM potential_run_duplicates ORDER BY accession_a, accession_b"""
            ).fetchall()
        return [dict(row) for row in rows]

    def claim_physical_file(
        self, file_key: str, source_url: str, expected_size: int | None = None
    ) -> dict[str, Any]:
        claim_token = f"{os.getpid()}:{uuid.uuid4().hex}"
        with self._connect() as connection:
            connection.execute("BEGIN IMMEDIATE")
            row = connection.execute(
                """SELECT path, checksum, expected_size, status, claim_token
                   FROM physical_files
                   WHERE file_key=?""",
                (file_key,),
            ).fetchone()
            if row and row["status"] == "downloaded" and row["path"] and Path(row["path"]).is_file():
                return {"action": "reuse", **dict(row)}
            if row and row["status"] == "downloading":
                existing_token = str(row["claim_token"] or "")
                with _CLAIM_LOCK:
                    is_active = bool(existing_token and existing_token in _ACTIVE_CLAIM_TOKENS)
                if is_active:
                    return {"action": "wait", **dict(row)}
            with _CLAIM_LOCK:
                _ACTIVE_CLAIM_TOKENS.add(claim_token)
            try:
                connection.execute(
                    """INSERT INTO physical_files(
                           file_key, source_url, expected_size, status, claim_token, updated_at
                       ) VALUES (?, ?, ?, 'downloading', ?, CURRENT_TIMESTAMP)
                       ON CONFLICT(file_key) DO UPDATE SET
                           source_url=excluded.source_url,
                           expected_size=excluded.expected_size,
                           status='downloading',
                           claim_token=excluded.claim_token,
                           updated_at=CURRENT_TIMESTAMP""",
                    (file_key, source_url, expected_size, claim_token),
                )
            except Exception:
                with _CLAIM_LOCK:
                    _ACTIVE_CLAIM_TOKENS.discard(claim_token)
                raise
        return {"action": "download", "claim_token": claim_token}

    def finish_physical_file(
        self,
        file_key: str,
        status: str,
        path: str = "",
        checksum: str = "",
        expected_size: int | None = None,
        claim_token: str | None = None,
    ) -> None:
        if status not in {"downloaded", "failed"}:
            raise ValueError(f"Unsupported physical-file status: {status}")
        with self._connect() as connection:
            if claim_token is None:
                row = connection.execute(
                    "SELECT claim_token FROM physical_files WHERE file_key=?",
                    (file_key,),
                ).fetchone()
                if row:
                    claim_token = str(row["claim_token"] or "")
            connection.execute(
                """UPDATE physical_files SET status=?, path=?, checksum=?,
                       expected_size=?, claim_token='', updated_at=CURRENT_TIMESTAMP
                   WHERE file_key=?""",
                (status, path, checksum, expected_size, file_key),
            )
        if claim_token:
            with _CLAIM_LOCK:
                _ACTIVE_CLAIM_TOKENS.discard(claim_token)

    def register_physical_file(
        self,
        file_key: str,
        source_url: str,
        path: str,
        checksum: str,
        expected_size: int,
    ) -> None:
        with self._connect() as connection:
            connection.execute(
                """INSERT INTO physical_files(
                       file_key, source_url, path, checksum, expected_size, status,
                       updated_at
                   ) VALUES (?, ?, ?, ?, ?, 'downloaded', CURRENT_TIMESTAMP)
                   ON CONFLICT(file_key) DO UPDATE SET
                       source_url=excluded.source_url,
                       path=excluded.path,
                       checksum=excluded.checksum,
                       expected_size=excluded.expected_size,
                       status='downloaded',
                       updated_at=CURRENT_TIMESTAMP""",
                (file_key, source_url, path, checksum, expected_size),
            )

    def link_run_file(self, accession: str, file_key: str, role: str = "") -> None:
        with self._connect() as connection:
            connection.execute(
                """INSERT OR REPLACE INTO run_files(run_accession, file_key, file_role)
                   VALUES (?, ?, ?)""",
                (accession, file_key, role),
            )

    def get_run_files(self, accession: str) -> list[dict[str, Any]]:
        with self._connect() as connection:
            rows = connection.execute(
                """SELECT rf.file_key, rf.file_role, pf.path, pf.checksum,
                          pf.status, pf.source_url
                   FROM run_files rf LEFT JOIN physical_files pf USING(file_key)
                   WHERE rf.run_accession=? ORDER BY rf.file_role""",
                (accession,),
            ).fetchall()
        return [dict(row) for row in rows]

    def set_download(
        self,
        accession: str,
        status: str,
        paths: list[str] | None = None,
        error: str = "",
        checksums: list[str] | None = None,
        source: str | None = None,
    ) -> None:
        """Store download state while preserving source when it is not supplied."""
        with self._connect() as connection:
            connection.execute(
                """
                INSERT INTO downloads(
                    run_accession, status, paths_json, checksums_json,
                    download_source, error, updated_at
                )
                VALUES (?, ?, ?, ?, ?, ?, CURRENT_TIMESTAMP)
                ON CONFLICT(run_accession) DO UPDATE SET
                    status=excluded.status,
                    paths_json=excluded.paths_json,
                    checksums_json=excluded.checksums_json,
                    download_source=CASE
                        WHEN excluded.download_source <> ''
                        THEN excluded.download_source
                        ELSE downloads.download_source
                    END,
                    error=excluded.error,
                    updated_at=CURRENT_TIMESTAMP
                """,
                (
                    accession,
                    status,
                    json.dumps(paths or []),
                    json.dumps(checksums or []),
                    source or "",
                    error,
                ),
            )

    def get_download(self, accession: str) -> dict[str, Any] | None:
        with self._connect() as connection:
            row = connection.execute(
                """SELECT status, paths_json, checksums_json, download_source,
                          error, updated_at
                   FROM downloads WHERE run_accession=?""",
                (accession,),
            ).fetchone()
        if row is None:
            return None
        return {
            "status": row["status"],
            "paths": json.loads(row["paths_json"]),
            "checksums": json.loads(row["checksums_json"]),
            "source": row["download_source"],
            "error": row["error"],
            "download_date": row["updated_at"],
        }

    def get_downloads(self, accessions: list[str]) -> dict[str, dict[str, Any]]:
        downloads: dict[str, dict[str, Any]] = {}
        with self._connect() as connection:
            for offset in range(0, len(accessions), 900):
                batch = accessions[offset : offset + 900]
                placeholders = ",".join("?" for _ in batch)
                rows = connection.execute(
                    f"""SELECT run_accession, status, paths_json, checksums_json,
                               download_source, error, updated_at
                        FROM downloads
                        WHERE run_accession IN ({placeholders})""",
                    batch,
                )
                for row in rows:
                    downloads[row["run_accession"]] = {
                        "status": row["status"],
                        "paths": json.loads(row["paths_json"]),
                        "checksums": json.loads(row["checksums_json"]),
                        "source": row["download_source"],
                        "error": row["error"],
                        "download_date": row["updated_at"],
                    }
        return downloads

    def get_search_cache(
        self, cache_key: str, ttl_hours: float
    ) -> list[dict[str, Any]] | None:
        with self._connect() as connection:
            row = connection.execute(
                "SELECT records_json, cached_at FROM search_cache WHERE cache_key=?",
                (cache_key,),
            ).fetchone()
        if row is None or time.time() - row["cached_at"] > ttl_hours * 3600:
            return None
        return json.loads(row["records_json"])

    def set_search_cache(self, cache_key: str, records: list[dict[str, Any]]) -> None:
        with self._connect() as connection:
            connection.execute(
                """
                INSERT INTO search_cache(cache_key, records_json, cached_at)
                VALUES (?, ?, ?)
                ON CONFLICT(cache_key) DO UPDATE SET
                    records_json=excluded.records_json,
                    cached_at=excluded.cached_at
                """,
                (cache_key, json.dumps(records, default=str), time.time()),
            )

    def create_discovery_search(
        self, search_id: str, cache_key: str, query: dict[str, Any], providers: list[str]
    ) -> None:
        with self._connect() as connection:
            connection.execute(
                """INSERT OR IGNORE INTO discovery_searches(
                       search_id, cache_key, query_json, status
                   ) VALUES (?, ?, ?, 'RUNNING')""",
                (search_id, cache_key, json.dumps(query, default=str)),
            )
            for provider in providers:
                connection.execute(
                    """INSERT OR IGNORE INTO discovery_provider_checkpoints(
                           search_id, provider
                       ) VALUES (?, ?)""",
                    (search_id, provider),
                )

    def get_discovery_search(self, search_id: str) -> dict[str, Any] | None:
        with self._connect() as connection:
            search = connection.execute(
                """SELECT search_id, cache_key, query_json, status, error,
                          created_at, updated_at
                   FROM discovery_searches WHERE search_id=?""",
                (search_id,),
            ).fetchone()
            if search is None:
                return None
            providers = connection.execute(
                """SELECT provider, search_params_json, cursor_json, records_retrieved,
                          records_processed, last_successful_page, status, error,
                          updated_at, active_attempt_id
                   FROM discovery_provider_checkpoints
                   WHERE search_id=? ORDER BY provider""",
                (search_id,),
            ).fetchall()
        return {
            "search_id": search["search_id"],
            "cache_key": search["cache_key"],
            "query": json.loads(search["query_json"]),
            "status": search["status"],
            "error": search["error"],
            "created_at": search["created_at"],
            "updated_at": search["updated_at"],
            "providers": {
                row["provider"]: {
                    "search_params": json.loads(row["search_params_json"]),
                    "cursor": json.loads(row["cursor_json"]),
                    "records_retrieved": row["records_retrieved"],
                    "records_processed": row["records_processed"],
                    "last_successful_page": row["last_successful_page"],
                    "status": row["status"],
                    "error": row["error"],
                    "updated_at": row["updated_at"],
                    "active_attempt_id": row["active_attempt_id"],
                }
                for row in providers
            },
        }

    def find_resumable_discovery(self, cache_key: str) -> dict[str, Any] | None:
        with self._connect() as connection:
            row = connection.execute(
                """SELECT search_id FROM discovery_searches
                   WHERE cache_key=? AND status IN (
                       'PARTIAL', 'INTERRUPTED', 'FAILED', 'INCOMPLETE'
                   )
                   ORDER BY updated_at DESC LIMIT 1""",
                (cache_key,),
            ).fetchone()
        return self.get_discovery_search(row["search_id"]) if row else None

    def save_discovery_page(
        self,
        search_id: str,
        provider: str,
        records: list[dict[str, Any]],
        search_params: dict[str, Any],
        cursor: dict[str, Any],
        page_number: int,
        status: str = "RUNNING",
    ) -> None:
        provider = provider.upper()
        if provider not in {"ENA", "NCBI"}:
            raise ValueError(f"Unsupported discovery provider: {provider}")
        with self._connect() as connection:
            connection.execute("BEGIN IMMEDIATE")
            valid_records = [
                record
                for record in records
                if str(record.get("run_accession", "")).strip()
            ]
            if not valid_records:
                raise ValueError(
                    f"Cannot checkpoint an empty {provider} discovery page"
                )
            connection.executemany(
                """INSERT INTO discovery_records(
                       search_id, run_accession, provider, metadata_json,
                       metadata_enriched
                   ) VALUES (?, ?, ?, ?, 1)
                   ON CONFLICT(search_id, run_accession, provider) DO UPDATE SET
                       metadata_json=excluded.metadata_json,
                       metadata_enriched=1,
                       updated_at=CURRENT_TIMESTAMP""",
                [
                    (
                        search_id,
                        str(record["run_accession"]),
                        provider,
                        json.dumps(record, default=str),
                    )
                    for record in valid_records
                ],
            )
            for record in valid_records:
                accession = str(record.get("run_accession", "")).strip()
                metadata_json = json.dumps(record, default=str)
                connection.execute(
                    """INSERT INTO runs(run_accession, metadata_json)
                       VALUES (?, ?)
                       ON CONFLICT(run_accession) DO NOTHING""",
                    (accession, metadata_json),
                )
                connection.execute(
                    """INSERT INTO canonical_runs(
                           canonical_accession, biosample_accession, metadata_json
                       ) VALUES (?, ?, ?)
                       ON CONFLICT(canonical_accession) DO NOTHING""",
                    (
                        accession,
                        str(record.get("biosample_accession") or ""),
                        metadata_json,
                    ),
                )
                connection.execute(
                    """INSERT OR IGNORE INTO repository_accessions(
                           repository, accession, canonical_accession
                       ) VALUES (?, ?, ?)""",
                    (provider, accession, accession),
                )
            connection.execute(
                """INSERT INTO discovery_provider_pages(
                       search_id, provider, page_number, record_count, cursor_json
                   ) VALUES (?, ?, ?, ?, ?)
                   ON CONFLICT(search_id, provider, page_number) DO UPDATE SET
                       record_count=excluded.record_count,
                       cursor_json=excluded.cursor_json""",
                (
                    search_id,
                    provider,
                    page_number,
                    len(valid_records),
                    json.dumps(cursor, default=str),
                ),
            )
            counts = connection.execute(
                """SELECT
                       COALESCE(SUM(page.record_count), 0) AS retrieved,
                       (SELECT COUNT(*) FROM discovery_records
                        WHERE search_id=? AND provider=?) AS processed
                   FROM discovery_provider_pages AS page
                   WHERE page.search_id=? AND page.provider=?""",
                (search_id, provider, search_id, provider),
            ).fetchone()
            checkpoint = connection.execute(
                """SELECT last_successful_page FROM discovery_provider_checkpoints
                   WHERE search_id=? AND provider=?""",
                (search_id, provider),
            ).fetchone()
            cursor_json = json.dumps(cursor, default=str)
            if checkpoint and page_number < checkpoint["last_successful_page"]:
                cursor_json = None
            connection.execute(
                """UPDATE discovery_provider_checkpoints
                   SET search_params_json=?,
                       cursor_json=COALESCE(?, cursor_json),
                       records_retrieved=?, records_processed=?,
                       last_successful_page=MAX(last_successful_page, ?),
                       status=?, error='',
                       updated_at=CURRENT_TIMESTAMP
                   WHERE search_id=? AND provider=?""",
                (
                    json.dumps(search_params, default=str),
                    cursor_json,
                    counts["retrieved"],
                    counts["processed"],
                    page_number,
                    status,
                    search_id,
                    provider,
                ),
            )
            connection.execute(
                """UPDATE discovery_searches SET status='RUNNING', error='',
                       updated_at=CURRENT_TIMESTAMP WHERE search_id=?""",
                (search_id,),
            )

    def ensure_active_discovery_attempt(
        self, search_id: str, provider: str = "NCBI"
    ) -> str | None:
        """Attach legacy NCBI checkpoint history to an isolated attempt."""
        provider = provider.upper()
        if provider != "NCBI":
            raise ValueError("Attempt isolation is currently supported for NCBI only")

        with self._connect() as connection:
            connection.execute("BEGIN IMMEDIATE")
            checkpoint = connection.execute(
                """SELECT active_attempt_id, status, search_params_json
                   FROM discovery_provider_checkpoints
                   WHERE search_id=? AND provider=?""",
                (search_id, provider),
            ).fetchone()

            if checkpoint is None:
                return None
            if checkpoint["active_attempt_id"]:
                return checkpoint["active_attempt_id"]

            attempt_id = str(uuid.uuid4())
            attempt_number = int(connection.execute(
                """SELECT COALESCE(MAX(attempt_number), 0) + 1
                   FROM discovery_provider_attempts
                   WHERE search_id=? AND provider=?""",
                (search_id, provider),
            ).fetchone()[0])

            connection.execute(
                """INSERT INTO discovery_provider_attempts(
                       attempt_id, search_id, provider, attempt_number,
                       status, search_params_json
                   ) VALUES (?, ?, ?, ?, ?, ?)""",
                (
                    attempt_id, search_id, provider, attempt_number,
                    checkpoint["status"], checkpoint["search_params_json"],
                ),
            )
            connection.execute(
                """INSERT OR IGNORE INTO discovery_attempt_pages(
                       attempt_id, page_number, record_count, cursor_json,
                       committed_at
                   )
                   SELECT ?, page_number, record_count, cursor_json,
                          committed_at
                   FROM discovery_provider_pages
                   WHERE search_id=? AND provider=?""",
                (attempt_id, search_id, provider),
            )
            connection.execute(
                """INSERT OR IGNORE INTO discovery_attempt_records(
                       attempt_id, run_accession
                   )
                   SELECT ?, run_accession
                   FROM discovery_records
                   WHERE search_id=? AND provider=?""",
                (attempt_id, search_id, provider),
            )
            connection.execute(
                """UPDATE discovery_provider_checkpoints
                   SET active_attempt_id=?
                   WHERE search_id=? AND provider=?
                     AND active_attempt_id IS NULL""",
                (attempt_id, search_id, provider),
            )
            return attempt_id

    def start_discovery_attempt(
        self,
        search_id: str,
        provider: str,
        search_params: dict[str, Any],
    ) -> str:
        """Start a new isolated discovery attempt for a provider."""
        provider = provider.upper()
        if provider != "NCBI":
            raise ValueError("Attempt isolation is currently supported for NCBI only")

        attempt_id = str(uuid.uuid4())
        with self._connect() as connection:
            connection.execute("BEGIN IMMEDIATE")
            checkpoint = connection.execute(
                """SELECT active_attempt_id
                   FROM discovery_provider_checkpoints
                   WHERE search_id=? AND provider=?""",
                (search_id, provider),
            ).fetchone()
            if checkpoint is None:
                raise ValueError(
                    f"No {provider} checkpoint exists for search {search_id}"
                )

            connection.execute(
                """UPDATE discovery_provider_attempts
                   SET status='SUPERSEDED', finished_at=CURRENT_TIMESTAMP
                   WHERE search_id=? AND provider=?
                     AND status IN ('PENDING', 'RUNNING', 'ACTIVE')""",
                (search_id, provider),
            )
            attempt_number = int(connection.execute(
                """SELECT COALESCE(MAX(attempt_number), 0) + 1
                   FROM discovery_provider_attempts
                   WHERE search_id=? AND provider=?""",
                (search_id, provider),
            ).fetchone()[0])

            connection.execute(
                """INSERT INTO discovery_provider_attempts(
                       attempt_id, search_id, provider, attempt_number,
                       status, search_params_json
                   ) VALUES (?, ?, ?, ?, 'RUNNING', ?)""",
                (
                    attempt_id,
                    search_id,
                    provider,
                    attempt_number,
                    json.dumps(search_params, default=str),
                ),
            )
            connection.execute(
                """UPDATE discovery_provider_checkpoints
                   SET active_attempt_id=?, search_params_json=?,
                       cursor_json='{"retstart": 0}',
                       records_retrieved=0, records_processed=0,
                       last_successful_page=-1, status='RUNNING', error='',
                       updated_at=CURRENT_TIMESTAMP
                   WHERE search_id=? AND provider=?""",
                (
                    attempt_id,
                    json.dumps(search_params, default=str),
                    search_id,
                    provider,
                ),
            )
            connection.execute(
                """UPDATE discovery_searches
                   SET status='RUNNING', error='',
                       updated_at=CURRENT_TIMESTAMP
                   WHERE search_id=?""",
                (search_id,),
            )
        return attempt_id

    def get_active_discovery_attempt(
        self, search_id: str, provider: str = "NCBI"
    ) -> dict[str, Any] | None:
        provider = provider.upper()
        with self._connect() as connection:
            row = connection.execute(
                """SELECT attempt.*
                   FROM discovery_provider_checkpoints AS checkpoint
                   JOIN discovery_provider_attempts AS attempt
                     ON attempt.attempt_id=checkpoint.active_attempt_id
                   WHERE checkpoint.search_id=? AND checkpoint.provider=?""",
                (search_id, provider),
            ).fetchone()
        if row is None:
            return None
        result = dict(row)
        result["search_params"] = json.loads(result.pop("search_params_json"))
        return result

    def get_active_attempt_counts(
        self, search_id: str, provider: str = "NCBI"
    ) -> dict[str, int]:
        provider = provider.upper()
        attempt = self.get_active_discovery_attempt(search_id, provider)
        if attempt is None:
            return {
                "records_retrieved": 0,
                "records_processed": 0,
                "last_successful_page": -1,
            }
        with self._connect() as connection:
            row = connection.execute(
                """SELECT
                       COALESCE(SUM(record_count), 0) AS records_retrieved,
                       (SELECT COUNT(*) FROM discovery_attempt_records
                        WHERE attempt_id=?) AS records_processed,
                       COALESCE(MAX(page_number), -1) AS last_successful_page
                   FROM discovery_attempt_pages
                   WHERE attempt_id=?""",
                (attempt["attempt_id"], attempt["attempt_id"]),
            ).fetchone()
        return {
            "records_retrieved": int(row["records_retrieved"]),
            "records_processed": int(row["records_processed"]),
            "last_successful_page": int(row["last_successful_page"]),
        }

    def get_last_nonempty_discovery_attempt_page(
        self, attempt_id: str
    ) -> dict[str, Any] | None:
        with self._connect() as connection:
            row = connection.execute(
                """SELECT page_number, record_count, cursor_json
                   FROM discovery_attempt_pages
                   WHERE attempt_id=? AND record_count>0
                   ORDER BY page_number DESC LIMIT 1""",
                (attempt_id,),
            ).fetchone()
        if row is None:
            return None
        return {
            "page_number": int(row["page_number"]),
            "record_count": int(row["record_count"]),
            "cursor": json.loads(row["cursor_json"]),
        }

    def save_ncbi_discovery_attempt_page(
        self,
        search_id: str,
        attempt_id: str,
        records: list[dict[str, Any]],
        search_params: dict[str, Any],
        cursor: dict[str, Any],
        page_number: int,
        status: str = "RUNNING",
    ) -> None:
        """Atomically save a page and its membership in the active NCBI attempt."""
        valid_records = [
            record for record in records
            if str(record.get("run_accession", "")).strip()
        ]
        if not valid_records:
            raise ValueError("Cannot checkpoint an empty NCBI discovery page")

        with self._connect() as connection:
            connection.execute("BEGIN IMMEDIATE")
            attempt = connection.execute(
                """SELECT search_id, provider, status
                   FROM discovery_provider_attempts
                   WHERE attempt_id=?""",
                (attempt_id,),
            ).fetchone()
            if (
                attempt is None
                or attempt["search_id"] != search_id
                or attempt["provider"] != "NCBI"
            ):
                raise ValueError("NCBI attempt does not belong to this search")
            checkpoint = connection.execute(
                """SELECT active_attempt_id
                   FROM discovery_provider_checkpoints
                   WHERE search_id=? AND provider='NCBI'""",
                (search_id,),
            ).fetchone()
            if checkpoint is None or checkpoint["active_attempt_id"] != attempt_id:
                raise RuntimeError(
                    "Refusing to commit a page to a superseded NCBI attempt"
                )

            connection.executemany(
                """INSERT INTO discovery_records(
                       search_id, run_accession, provider, metadata_json,
                       metadata_enriched
                   ) VALUES (?, ?, 'NCBI', ?, 1)
                   ON CONFLICT(search_id, run_accession, provider) DO UPDATE SET
                       metadata_json=excluded.metadata_json,
                       metadata_enriched=1,
                       updated_at=CURRENT_TIMESTAMP""",
                [
                    (
                        search_id,
                        str(record["run_accession"]).strip(),
                        json.dumps(record, default=str),
                    )
                    for record in valid_records
                ],
            )

            for record in valid_records:
                accession = str(record["run_accession"]).strip()
                metadata_json = json.dumps(record, default=str)
                connection.execute(
                    """INSERT INTO runs(run_accession, metadata_json)
                       VALUES (?, ?)
                       ON CONFLICT(run_accession) DO NOTHING""",
                    (accession, metadata_json),
                )
                connection.execute(
                    """INSERT INTO canonical_runs(
                           canonical_accession, biosample_accession, metadata_json
                       ) VALUES (?, ?, ?)
                       ON CONFLICT(canonical_accession) DO NOTHING""",
                    (
                        accession,
                        str(record.get("biosample_accession") or ""),
                        metadata_json,
                    ),
                )
                connection.execute(
                    """INSERT OR IGNORE INTO repository_accessions(
                           repository, accession, canonical_accession
                       ) VALUES ('NCBI', ?, ?)""",
                    (accession, accession),
                )
                connection.execute(
                    """INSERT OR IGNORE INTO discovery_attempt_records(
                           attempt_id, run_accession
                       ) VALUES (?, ?)""",
                    (attempt_id, accession),
                )

            connection.execute(
                """INSERT INTO discovery_attempt_pages(
                       attempt_id, page_number, record_count, cursor_json
                   ) VALUES (?, ?, ?, ?)
                   ON CONFLICT(attempt_id, page_number) DO UPDATE SET
                       record_count=excluded.record_count,
                       cursor_json=excluded.cursor_json,
                       committed_at=CURRENT_TIMESTAMP""",
                (
                    attempt_id,
                    page_number,
                    len(valid_records),
                    json.dumps(cursor, default=str),
                ),
            )
            counts = connection.execute(
                """SELECT
                       COALESCE(SUM(record_count), 0) AS retrieved,
                       (SELECT COUNT(*) FROM discovery_attempt_records
                        WHERE attempt_id=?) AS processed
                   FROM discovery_attempt_pages
                   WHERE attempt_id=?""",
                (attempt_id, attempt_id),
            ).fetchone()
            connection.execute(
                """UPDATE discovery_provider_checkpoints
                   SET search_params_json=?, cursor_json=?,
                       records_retrieved=?, records_processed=?,
                       last_successful_page=MAX(last_successful_page, ?),
                       status=?, error='', updated_at=CURRENT_TIMESTAMP
                   WHERE search_id=? AND provider='NCBI'
                     AND active_attempt_id=?""",
                (
                    json.dumps(search_params, default=str),
                    json.dumps(cursor, default=str),
                    int(counts["retrieved"]),
                    int(counts["processed"]),
                    page_number,
                    status,
                    search_id,
                    attempt_id,
                ),
            )
            connection.execute(
                """UPDATE discovery_provider_attempts
                   SET status='RUNNING', search_params_json=?,
                       finished_at=NULL
                   WHERE attempt_id=?""",
                (json.dumps(search_params, default=str), attempt_id),
            )
            connection.execute(
                """UPDATE discovery_searches
                   SET status='RUNNING', error='',
                       updated_at=CURRENT_TIMESTAMP
                   WHERE search_id=?""",
                (search_id,),
            )

    def set_discovery_provider_status(
        self, search_id: str, provider: str, status: str, error: str = ""
    ) -> None:
        allowed = {
            "PENDING",
            "RUNNING",
            "COMPLETE",
            "INCOMPLETE",
            "PARTIAL",
            "INTERRUPTED",
            "FAILED",
            "INCOMPLETE_LIMIT_REACHED",
        }
        if status not in allowed:
            raise ValueError(f"Unsupported discovery status: {status}")
        with self._connect() as connection:
            connection.execute(
                """UPDATE discovery_provider_checkpoints
                   SET status=?, error=?, updated_at=CURRENT_TIMESTAMP
                   WHERE search_id=? AND provider=?""",
                (status, error, search_id, provider.upper()),
            )
            if provider.upper() == "NCBI":
                terminal = status not in {"PENDING", "RUNNING"}
                connection.execute(
                    """UPDATE discovery_provider_attempts
                       SET status=?,
                           finished_at=CASE WHEN ? THEN CURRENT_TIMESTAMP
                                            ELSE NULL END
                       WHERE attempt_id=(
                           SELECT active_attempt_id
                           FROM discovery_provider_checkpoints
                           WHERE search_id=? AND provider='NCBI'
                       )""",
                    (status, int(terminal), search_id),
                )
            statuses = [
                row["status"]
                for row in connection.execute(
                    """SELECT status FROM discovery_provider_checkpoints
                       WHERE search_id=?""",
                    (search_id,),
                )
            ]
            if any(value == "FAILED" for value in statuses):
                search_status = "FAILED"
            elif any(value == "INTERRUPTED" for value in statuses):
                search_status = "INTERRUPTED"
            elif any(value == "INCOMPLETE" for value in statuses):
                search_status = "INCOMPLETE"
            elif any(value == "PARTIAL" for value in statuses):
                search_status = "PARTIAL"
            elif any(value in {"PENDING", "RUNNING"} for value in statuses):
                search_status = "RUNNING"
            elif "INCOMPLETE_LIMIT_REACHED" in statuses:
                search_status = "INCOMPLETE_LIMIT_REACHED"
            else:
                search_status = "COMPLETE"
            connection.execute(
                """UPDATE discovery_searches SET status=?, error=?,
                       updated_at=CURRENT_TIMESTAMP WHERE search_id=?""",
                (
                    search_status,
                    error if search_status in {"FAILED", "INTERRUPTED"} else "",
                    search_id,
                ),
            )

    def update_discovery_provider_checkpoint(
        self,
        search_id: str,
        provider: str,
        search_params: dict[str, Any],
        cursor: dict[str, Any],
        status: str = "RUNNING",
    ) -> None:
        with self._connect() as connection:
            connection.execute(
                """UPDATE discovery_provider_checkpoints
                   SET search_params_json=?, cursor_json=?, status=?, error='',
                       updated_at=CURRENT_TIMESTAMP
                   WHERE search_id=? AND provider=?""",
                (
                    json.dumps(search_params, default=str),
                    json.dumps(cursor, default=str),
                    status,
                    search_id,
                    provider.upper(),
                ),
            )
            connection.execute(
                """UPDATE discovery_searches SET status='RUNNING', error='',
                       updated_at=CURRENT_TIMESTAMP WHERE search_id=?""",
                (search_id,),
            )

    def get_discovery_records(
        self, search_id: str, provider: str | None = None
    ) -> list[dict[str, Any]]:
        with self._connect() as connection:
            if provider:
                rows = connection.execute(
                    """SELECT metadata_json FROM discovery_records
                       WHERE search_id=? AND provider=?
                       ORDER BY run_accession""",
                    (search_id, provider.upper()),
                )
            else:
                rows = connection.execute(
                    """SELECT metadata_json FROM discovery_records
                       WHERE search_id=?
                       ORDER BY provider, run_accession""",
                    (search_id,),
                )
            return [json.loads(row["metadata_json"]) for row in rows]

    def get_discovery_records_for_accessions(
        self, search_id: str, provider: str, accessions: list[str]
    ) -> dict[str, dict[str, Any]]:
        unique_accessions = list(dict.fromkeys(
            accession for accession in accessions if accession
        ))
        records: dict[str, dict[str, Any]] = {}
        with self._connect() as connection:
            for start in range(0, len(unique_accessions), 500):
                batch = unique_accessions[start : start + 500]
                placeholders = ",".join("?" for _ in batch)
                rows = connection.execute(
                    f"""SELECT run_accession, metadata_json FROM discovery_records
                        WHERE search_id=? AND provider=?
                          AND run_accession IN ({placeholders})""",
                    (search_id, provider.upper(), *batch),
                )
                records.update(
                    {
                        row["run_accession"]: json.loads(row["metadata_json"])
                        for row in rows
                    }
                )
        return records

    def get_last_nonempty_discovery_page(
        self, search_id: str, provider: str
    ) -> dict[str, Any] | None:
        with self._connect() as connection:
            row = connection.execute(
                """SELECT page_number, record_count, cursor_json
                   FROM discovery_provider_pages
                   WHERE search_id=? AND provider=? AND record_count>0
                   ORDER BY page_number DESC LIMIT 1""",
                (search_id, provider.upper()),
            ).fetchone()
        if row is None:
            return None
        return {
            "page_number": row["page_number"],
            "record_count": row["record_count"],
            "cursor": json.loads(row["cursor_json"]),
        }

    def get_discovery_provider_accessions(
        self, search_id: str, provider: str
    ) -> list[str]:
        with self._connect() as connection:
            rows = connection.execute(
                """SELECT run_accession FROM discovery_records
                   WHERE search_id=? AND provider=?
                   ORDER BY run_accession""",
                (search_id, provider.upper()),
            )
            return [row["run_accession"] for row in rows]

    def iter_discovery_records_for_accessions(
        self, search_id: str, accessions: list[str]
    ) -> Iterator[tuple[str, list[dict[str, Any]]]]:
        with self._connect() as connection:
            for accession in accessions:
                rows = connection.execute(
                    """SELECT metadata_json FROM discovery_records
                       WHERE search_id=? AND run_accession=?
                       ORDER BY provider""",
                    (search_id, accession),
                )
                yield accession, [
                    json.loads(row["metadata_json"]) for row in rows
                ]

    def iter_discovery_records_interleaved(
        self, search_id: str, start_provider: str
    ) -> Iterator[tuple[str, list[dict[str, Any]]]]:
        first_provider = start_provider.upper()
        if first_provider not in {"ENA", "NCBI"}:
            raise ValueError(f"Unsupported first provider: {start_provider}")
        with self._connect() as connection:
            rows = connection.execute(
                """
                WITH scoped_records AS (
                    SELECT dr.search_id, dr.run_accession, dr.provider,
                           dr.metadata_json
                    FROM discovery_records AS dr
                    WHERE dr.search_id=?
                      AND (
                          dr.provider='ENA'
                          OR (
                              dr.provider='NCBI'
                              AND EXISTS (
                                  SELECT 1
                                  FROM discovery_provider_checkpoints AS cp
                                  JOIN discovery_attempt_records AS ar
                                    ON ar.attempt_id=cp.active_attempt_id
                                  WHERE cp.search_id=dr.search_id
                                    AND cp.provider='NCBI'
                                    AND ar.run_accession=dr.run_accession
                              )
                          )
                      )
                ),
                ranked AS (
                    SELECT run_accession, provider,
                           ROW_NUMBER() OVER (
                               PARTITION BY provider ORDER BY run_accession
                           ) AS provider_rank
                    FROM scoped_records
                ),
                ordered AS (
                    SELECT run_accession,
                           MIN(
                               (provider_rank - 1) * 2
                               + CASE WHEN provider=? THEN 0 ELSE 1 END
                           ) AS selection_order
                    FROM ranked
                    GROUP BY run_accession
                )
                SELECT records.run_accession, records.metadata_json
                FROM ordered
                JOIN scoped_records AS records
                  ON records.run_accession=ordered.run_accession
                ORDER BY ordered.selection_order, records.provider
                """,
                (search_id, first_provider),
            )
            current_accession = ""
            provider_records: list[dict[str, Any]] = []
            for row in rows:
                accession = str(row["run_accession"])
                if current_accession and accession != current_accession:
                    yield current_accession, provider_records
                    provider_records = []
                current_accession = accession
                provider_records.append(json.loads(row["metadata_json"]))
            if current_accession:
                yield current_accession, provider_records

    def get_discovery_record_counts(self, search_id: str) -> dict[str, int]:
        with self._connect() as connection:
            row = connection.execute(
                """
                WITH scoped_records AS (
                    SELECT dr.run_accession, dr.provider
                    FROM discovery_records AS dr
                    WHERE dr.search_id=?
                      AND (
                          dr.provider='ENA'
                          OR (
                              dr.provider='NCBI'
                              AND EXISTS (
                                  SELECT 1
                                  FROM discovery_provider_checkpoints AS cp
                                  JOIN discovery_attempt_records AS ar
                                    ON ar.attempt_id=cp.active_attempt_id
                                  WHERE cp.search_id=dr.search_id
                                    AND cp.provider='NCBI'
                                    AND ar.run_accession=dr.run_accession
                              )
                          )
                      )
                )
                SELECT COUNT(*) AS provider_records,
                       COUNT(DISTINCT run_accession) AS unique_runs,
                       COUNT(DISTINCT CASE WHEN provider='ENA'
                           THEN run_accession END) AS ena_unique_runs,
                       COUNT(DISTINCT CASE WHEN provider='NCBI'
                           THEN run_accession END) AS ncbi_unique_runs
                FROM scoped_records
                """,
                (search_id,),
            ).fetchone()
        return {
            "provider_records": int(row["provider_records"]),
            "unique_runs": int(row["unique_runs"]),
            "ena_unique_runs": int(row["ena_unique_runs"]),
            "ncbi_unique_runs": int(row["ncbi_unique_runs"]),
        }

    def finish_discovery_search(self, search_id: str, status: str) -> None:
        allowed = {
            "COMPLETE",
            "INCOMPLETE",
            "PARTIAL",
            "INTERRUPTED",
            "FAILED",
            "INCOMPLETE_LIMIT_REACHED",
        }
        if status not in allowed:
            raise ValueError(f"Unsupported discovery status: {status}")
        with self._connect() as connection:
            connection.execute(
                """UPDATE discovery_searches SET status=?, error='',
                       updated_at=CURRENT_TIMESTAMP WHERE search_id=?""",
                (status, search_id),
            )

    def _validate_active_ncbi_attempt(
        self, connection: sqlite3.Connection, search_id: str, attempt_id: str
    ) -> None:
        attempt = connection.execute(
            """SELECT search_id, provider
               FROM discovery_provider_attempts WHERE attempt_id=?""",
            (attempt_id,),
        ).fetchone()
        checkpoint = connection.execute(
            """SELECT active_attempt_id
               FROM discovery_provider_checkpoints
               WHERE search_id=? AND provider='NCBI'""",
            (search_id,),
        ).fetchone()

        if (
            attempt is None
            or attempt["search_id"] != search_id
            or attempt["provider"] != "NCBI"
        ):
            raise ValueError("NCBI attempt does not belong to this search")
        if checkpoint is None or checkpoint["active_attempt_id"] != attempt_id:
            raise RuntimeError(
                "Refusing to modify a superseded NCBI attempt"
            )

    def save_ncbi_biosample_batch(
        self,
        search_id: str,
        attempt_id: str,
        biosamples: list[dict[str, Any]],
        search_params: dict[str, Any],
        cursor: dict[str, Any],
        status: str = "RUNNING",
    ) -> None:
        """Atomically persist BioSamples and their stage cursor."""
        valid = [
            item for item in biosamples
            if str(item.get("biosample_uid", "")).strip()
        ]
        if not valid:
            raise ValueError("Cannot checkpoint an empty BioSample batch")

        with self._connect() as connection:
            connection.execute("BEGIN IMMEDIATE")
            self._validate_active_ncbi_attempt(
                connection, search_id, attempt_id
            )

            connection.executemany(
                """INSERT INTO ncbi_biosamples(
                       attempt_id, biosample_uid, biosample_accession,
                       status, metadata_json
                   ) VALUES (?, ?, ?, ?, ?)
                   ON CONFLICT(attempt_id, biosample_uid) DO UPDATE SET
                       biosample_accession=excluded.biosample_accession,
                       status=excluded.status,
                       metadata_json=excluded.metadata_json,
                       updated_at=CURRENT_TIMESTAMP""",
                [
                    (
                        attempt_id,
                        str(item["biosample_uid"]).strip(),
                        str(item.get("biosample_accession") or "").strip(),
                        str(item.get("status") or "DISCOVERED"),
                        json.dumps(item.get("metadata", {}), default=str),
                    )
                    for item in valid
                ],
            )

            params_json = json.dumps(search_params, default=str)
            cursor_json = json.dumps(cursor, default=str)

            connection.execute(
                """UPDATE discovery_provider_checkpoints
                   SET search_params_json=?, cursor_json=?, status=?,
                       error='', updated_at=CURRENT_TIMESTAMP
                   WHERE search_id=? AND provider='NCBI'
                     AND active_attempt_id=?""",
                (params_json, cursor_json, status, search_id, attempt_id),
            )
            connection.execute(
                """UPDATE discovery_provider_attempts
                   SET search_params_json=?, status='RUNNING',
                       finished_at=NULL
                   WHERE attempt_id=?""",
                (params_json, attempt_id),
            )
            connection.execute(
                """UPDATE discovery_searches
                   SET status='RUNNING', error='',
                       updated_at=CURRENT_TIMESTAMP
                   WHERE search_id=?""",
                (search_id,),
            )

    def save_ncbi_biosample_run_links(
        self,
        search_id: str,
        attempt_id: str,
        links: list[dict[str, Any]],
        search_params: dict[str, Any],
        cursor: dict[str, Any],
        status: str = "RUNNING",
    ) -> None:
        """Atomically persist BioSample-to-SRA links and their stage cursor."""
        valid = [
            item for item in links
            if str(item.get("biosample_uid", "")).strip()
            and str(item.get("sra_uid", "")).strip()
        ]
        if not valid:
            raise ValueError("Cannot checkpoint an empty BioSample/SRA link batch")

        with self._connect() as connection:
            connection.execute("BEGIN IMMEDIATE")
            self._validate_active_ncbi_attempt(
                connection, search_id, attempt_id
            )

            connection.executemany(
                """INSERT INTO ncbi_biosample_runs(
                       attempt_id, biosample_uid, sra_uid,
                       run_accession, metadata_json
                   ) VALUES (?, ?, ?, ?, ?)
                   ON CONFLICT(attempt_id, biosample_uid, sra_uid) DO UPDATE SET
                       run_accession=excluded.run_accession,
                       metadata_json=excluded.metadata_json,
                       updated_at=CURRENT_TIMESTAMP""",
                [
                    (
                        attempt_id,
                        str(item["biosample_uid"]).strip(),
                        str(item["sra_uid"]).strip(),
                        str(item.get("run_accession") or "").strip(),
                        json.dumps(item.get("metadata", {}), default=str),
                    )
                    for item in valid
                ],
            )

            params_json = json.dumps(search_params, default=str)
            cursor_json = json.dumps(cursor, default=str)

            connection.execute(
                """UPDATE discovery_provider_checkpoints
                   SET search_params_json=?, cursor_json=?, status=?,
                       error='', updated_at=CURRENT_TIMESTAMP
                   WHERE search_id=? AND provider='NCBI'
                     AND active_attempt_id=?""",
                (params_json, cursor_json, status, search_id, attempt_id),
            )
            connection.execute(
                """UPDATE discovery_provider_attempts
                   SET search_params_json=?, status='RUNNING',
                       finished_at=NULL
                   WHERE attempt_id=?""",
                (params_json, attempt_id),
            )
            connection.execute(
                """UPDATE discovery_searches
                   SET status='RUNNING', error='',
                       updated_at=CURRENT_TIMESTAMP
                   WHERE search_id=?""",
                (search_id,),
            )

    def get_ncbi_biosamples(
        self, attempt_id: str
    ) -> list[dict[str, Any]]:
        """Return BioSamples staged for an NCBI attempt."""
        with self._connect() as connection:
            rows = connection.execute(
                """SELECT biosample_uid, biosample_accession, status,
                          metadata_json
                   FROM ncbi_biosamples
                   WHERE attempt_id=?
                   ORDER BY biosample_uid""",
                (attempt_id,),
            ).fetchall()

        return [
            {
                "biosample_uid": row["biosample_uid"],
                "biosample_accession": row["biosample_accession"],
                "status": row["status"],
                "metadata": json.loads(row["metadata_json"]),
            }
            for row in rows
        ]

    def get_ncbi_biosample_run_links(
        self, attempt_id: str
    ) -> list[dict[str, Any]]:
        """Return all persisted BioSample-to-SRA mappings for an attempt."""
        with self._connect() as connection:
            rows = connection.execute(
                """SELECT biosample_uid, sra_uid, run_accession,
                          metadata_json
                   FROM ncbi_biosample_runs
                   WHERE attempt_id=?
                   ORDER BY biosample_uid, sra_uid""",
                (attempt_id,),
            ).fetchall()

        return [
            {
                "biosample_uid": row["biosample_uid"],
                "sra_uid": row["sra_uid"],
                "run_accession": row["run_accession"],
                "metadata": json.loads(row["metadata_json"]),
            }
            for row in rows
        ]


    def save_ncbi_sra_uid_batch(
        self,
        search_id: str,
        attempt_id: str,
        sra_uids: list[dict[str, Any]],
        search_params: dict[str, Any],
        cursor: dict[str, Any],
        status: str = "RUNNING",
    ) -> None:
        """Atomically persist SRA UID candidates and their stage cursor."""
        valid = [
            item for item in sra_uids
            if str(item.get("sra_uid", "")).strip()
        ]
        if not valid:
            raise ValueError("Cannot checkpoint an empty SRA UID batch")

        with self._connect() as connection:
            connection.execute("BEGIN IMMEDIATE")
            self._validate_active_ncbi_attempt(
                connection, search_id, attempt_id
            )

            connection.executemany(
                """INSERT INTO ncbi_sra_uids(
                       attempt_id, sra_uid, biosample_uid,
                       status, metadata_json
                   ) VALUES (?, ?, ?, ?, ?)
                   ON CONFLICT(attempt_id, sra_uid) DO UPDATE SET
                       biosample_uid=COALESCE(
                           excluded.biosample_uid,
                           ncbi_sra_uids.biosample_uid
                       ),
                       status=excluded.status,
                       metadata_json=excluded.metadata_json,
                       updated_at=CURRENT_TIMESTAMP""",
                [
                    (
                        attempt_id,
                        str(item["sra_uid"]).strip(),
                        str(item.get("biosample_uid") or "").strip() or None,
                        str(item.get("status") or "DISCOVERED"),
                        json.dumps(item.get("metadata", {}), default=str),
                    )
                    for item in valid
                ],
            )

            params_json = json.dumps(search_params, default=str)
            cursor_json = json.dumps(cursor, default=str)

            updated = connection.execute(
                """UPDATE discovery_provider_checkpoints
                   SET search_params_json=?, cursor_json=?, status=?,
                       error='', updated_at=CURRENT_TIMESTAMP
                   WHERE search_id=? AND provider='NCBI'
                     AND active_attempt_id=?""",
                (params_json, cursor_json, status, search_id, attempt_id),
            )
            if updated.rowcount != 1:
                raise RuntimeError(
                    "SRA UID batch checkpoint failed: active attempt changed"
                )

            connection.execute(
                """UPDATE discovery_provider_attempts
                   SET search_params_json=?, status='RUNNING',
                       finished_at=NULL
                   WHERE attempt_id=?""",
                (params_json, attempt_id),
            )
            connection.execute(
                """UPDATE discovery_searches
                   SET status='RUNNING', error='',
                       updated_at=CURRENT_TIMESTAMP
                   WHERE search_id=?""",
                (search_id,),
            )

    def get_ncbi_sra_uids(
        self, attempt_id: str
    ) -> list[dict[str, Any]]:
        """Return SRA UID candidates staged for an NCBI attempt."""
        with self._connect() as connection:
            rows = connection.execute(
                """SELECT sra_uid, biosample_uid, status, metadata_json
                   FROM ncbi_sra_uids
                   WHERE attempt_id=?
                   ORDER BY sra_uid""",
                (attempt_id,),
            ).fetchall()

        return [
            {
                "sra_uid": row["sra_uid"],
                "biosample_uid": row["biosample_uid"],
                "status": row["status"],
                "metadata": json.loads(row["metadata_json"]),
            }
            for row in rows
        ]

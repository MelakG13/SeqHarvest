"""SQLite-backed record store: every record is written as it is discovered, so memory stays flat (millions of
records), an interrupted run keeps what it found, and a restarted run resumes downloads from stored state."""

from __future__ import annotations

import json
import sqlite3
from dataclasses import fields
from pathlib import Path
from typing import Any, Iterable, Iterator

from .dedup import ORDER, bucket_keys, group_id, preferred_key, resolve_groups
from .schema import StandardRecord

_COLS = [f.name for f in fields(StandardRecord)]
_INT = {"genome_length", "file_size"}
_REAL = {"completeness", "ambiguous_fraction"}
#: columns owned by downloads/dedup: a re-run of the same search must not erase them
_STATE = {"file_path", "file_size", "checksum", "download_status", "file_sha256", "sequence_sha256",
          "sequence_sha256_normalized", "preferred", "duplicate_group_id", "duplicate_basis"}


def _ddl() -> str:
    cols = []
    for c in _COLS:
        t = "INTEGER" if c in _INT or c == "preferred" else "REAL" if c in _REAL else "TEXT"
        cols.append(f"{c} {t}")
    cols.append("adapter TEXT")
    cols.append("in_scope INTEGER DEFAULT 1")
    return ("CREATE TABLE IF NOT EXISTS records (id INTEGER PRIMARY KEY, " + ", ".join(cols) +
            ", UNIQUE(repository, accession, data_type))")


class RecordStore:
    def __init__(self, path: str | Path, cache_bytes: int | None = None):
        self.path = Path(path)
        if str(path) != ":memory:":
            self.path.parent.mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(str(path), timeout=60, check_same_thread=False)
        self.db.row_factory = sqlite3.Row
        self.db.execute("PRAGMA journal_mode=WAL")
        self.db.execute("PRAGMA synchronous=NORMAL")
        if cache_bytes:
            self.db.execute(f"PRAGMA cache_size=-{max(1024, int(cache_bytes) // 1024)}")   # negative = KiB
        self.db.execute(_ddl())
        cols = {r[1] for r in self.db.execute("PRAGMA table_info(records)")}
        if "in_scope" not in cols:
            self.db.execute("ALTER TABLE records ADD COLUMN in_scope INTEGER DEFAULT 1")
        for c in _COLS:                                   # databases from older versions gain the new columns
            if c not in cols:
                t = "INTEGER" if c in _INT or c == "preferred" else "REAL" if c in _REAL else "TEXT"
                self.db.execute(f"ALTER TABLE records ADD COLUMN {c} {t}")
        self.db.execute("CREATE TABLE IF NOT EXISTS reconciliation (id INTEGER PRIMARY KEY, source_repository TEXT, "
                        "source_accession TEXT, target_repository TEXT, status TEXT, target_accessions TEXT, "
                        "detail TEXT, checked_at TEXT, current INTEGER DEFAULT 1, "
                        "UNIQUE(source_repository, source_accession, target_repository))")
        if "current" not in {r[1] for r in self.db.execute("PRAGMA table_info(reconciliation)")}:
            self.db.execute("ALTER TABLE reconciliation ADD COLUMN current INTEGER DEFAULT 1")
        for ix in ("download_status", "duplicate_group_id", "country", "data_type", "in_scope"):
            self.db.execute(f"CREATE INDEX IF NOT EXISTS ix_{ix} ON records({ix})")
        self.db.commit()

    # ---------------------------------------------------------------- scope
    @staticmethod
    def _w(where: str = "") -> str:
        """Every read is limited to the records of the current search (older rows stay for their download state)."""
        return "WHERE in_scope=1" + (f" AND ({where})" if where else "")

    def begin_search(self) -> None:
        """Start a search: rows from earlier searches leave the scope but keep their download state, so an
        identical search resumes where the last one stopped and a different one is not polluted by old rows."""
        self.db.execute("UPDATE records SET in_scope=0")
        self.db.execute("UPDATE reconciliation SET current=0")   # kept as a cache (found / not_found); `current` = used by this search
        self.db.commit()

    def add_reconciliation(self, rows: Iterable[dict[str, Any]]) -> None:
        self.db.executemany(
            "INSERT OR REPLACE INTO reconciliation (source_repository, source_accession, target_repository, status, "
            "target_accessions, detail, checked_at, current) VALUES (:source_repository, :source_accession, :target_repository, "
            ":status, :target_accessions, :detail, :checked_at, 1)", list(rows))
        self.db.commit()

    def cached_reconciliation(self, source_repository: str, accession: str, target: str):
        return self.db.execute(
            "SELECT status, target_accessions, detail, checked_at FROM reconciliation WHERE source_repository=? "
            "AND source_accession=? AND target_repository=?", (source_repository, accession, target)).fetchone()

    def touch_reconciliation(self, source_repository: str, accession: str, target: str) -> None:
        self.db.execute("UPDATE reconciliation SET current=1 WHERE source_repository=? AND source_accession=? AND target_repository=?",
                        (source_repository, accession, target))

    def rescope_reconciled(self, target: str, accessions: list[str]) -> int:
        """Bring records located by an earlier reconciliation back into the current scope; returns how many exist."""
        n = 0
        for a in accessions:
            cur = self.db.execute("UPDATE records SET in_scope=1 WHERE adapter=? AND accession=? AND data_type='raw_reads' "
                                  "AND discovery_method='reconciliation'", (target, a))
            n += cur.rowcount
        self.db.commit()
        return n

    def add_secondary(self, records: Iterable[StandardRecord], adapter: str) -> int:
        """Add records found by reconciliation or expansion WITHOUT touching a record the query itself found.

        A row already in the current scope is left exactly as it is (its discovery_method stays 'query'). A stale row
        from an earlier search is refreshed and brought back into scope. Returns the number of rows added to the scope."""
        added = 0
        names = _COLS + ["adapter"]
        for r in records:
            hit = self.db.execute("SELECT id, in_scope FROM records WHERE repository=? AND accession=? AND data_type=?",
                                  (r.repository, r.accession, r.data_type)).fetchone()
            if hit and hit["in_scope"]:
                continue
            vals = self._values(r, adapter)
            if hit:
                sets = ", ".join(f"{c}=?" for c in names if c not in ("repository", "accession", "data_type")
                                 and c not in _STATE)
                keep = [v for c, v in zip(names, vals) if c not in ("repository", "accession", "data_type") and c not in _STATE]
                self.db.execute(f"UPDATE records SET {sets}, in_scope=1 WHERE id=?", keep + [hit["id"]])
            else:
                self.db.execute(f"INSERT INTO records ({', '.join(names)}) VALUES ({', '.join('?' * len(names))})", vals)
            added += 1
        self.db.commit()
        return added

    # ---------------------------------------------------------------- writing
    @staticmethod
    def _values(r: StandardRecord, adapter: str) -> list[Any]:
        row = r.__dict__
        out = []
        for c in _COLS:
            v = row[c]
            if c == "raw_metadata":
                v = json.dumps(v, ensure_ascii=False, default=str)
            elif c == "preferred":
                v = int(bool(v))
            out.append(v)
        return out + [adapter]

    def add_many(self, records: Iterable[StandardRecord], adapter: str, batch: int = 2000) -> int:
        """Insert (or refresh metadata of) records without touching download/dedup state. Returns rows seen."""
        names = _COLS + ["adapter"]
        update = ", ".join(f"{c}=excluded.{c}" for c in _COLS if c not in _STATE and c not in ("repository", "accession", "data_type"))
        sql = (f"INSERT INTO records ({', '.join(names)}) VALUES ({', '.join('?' * len(names))}) "
               f"ON CONFLICT(repository, accession, data_type) DO UPDATE SET {update}, adapter=excluded.adapter, in_scope=1")
        n, buf = 0, []
        try:
            for r in records:
                buf.append(self._values(r, adapter))
                n += 1
                if len(buf) >= batch:
                    self.db.executemany(sql, buf); self.db.commit(); buf = []
        finally:                                   # a repository that fails mid-way still keeps what it already delivered
            if buf:
                self.db.executemany(sql, buf); self.db.commit()
        return n

    def update(self, rid: int, **values: Any) -> None:
        sets = ", ".join(f"{k}=?" for k in values)
        self.db.execute(f"UPDATE records SET {sets} WHERE id=?", [*values.values(), rid])
        self.db.commit()

    def keep_only_accessions(self, accessions: set[str]) -> int:
        """Take rows whose accession was not requested out of the current scope (nothing is deleted)."""
        accessions = list(accessions)
        self.db.execute("CREATE TEMP TABLE IF NOT EXISTS _want (a TEXT PRIMARY KEY)")
        self.db.execute("DELETE FROM _want")
        self.db.executemany("INSERT OR IGNORE INTO _want VALUES (?)", [(a,) for a in accessions])
        cur = self.db.execute("UPDATE records SET in_scope=0 WHERE in_scope=1 AND accession NOT IN (SELECT a FROM _want)")
        self.db.commit()
        return cur.rowcount

    def drop_accessions(self, accessions: set[str]) -> int:
        """Take the listed accessions (every repository's copy) out of the current scope (nothing is deleted)."""
        accessions = list(accessions)
        if not accessions:
            return 0
        self.db.execute("CREATE TEMP TABLE IF NOT EXISTS _drop (a TEXT PRIMARY KEY)")
        self.db.execute("DELETE FROM _drop")
        self.db.executemany("INSERT OR IGNORE INTO _drop VALUES (?)", [(a,) for a in accessions])
        cur = self.db.execute("UPDATE records SET in_scope=0 WHERE in_scope=1 AND accession IN (SELECT a FROM _drop)")
        self.db.commit()
        return cur.rowcount

    # ---------------------------------------------------------------- reading
    def _record(self, row: sqlite3.Row) -> StandardRecord:
        d = {c: row[c] for c in _COLS}
        d["raw_metadata"] = json.loads(d["raw_metadata"] or "{}")
        d["preferred"] = bool(d["preferred"])
        for c in _COLS:
            if d[c] is None and c not in _INT and c not in _REAL and c != "raw_metadata":
                d[c] = ""
        rec = StandardRecord(**d)
        rec._id = row["id"]                    # type: ignore[attr-defined]
        rec._adapter = row["adapter"]          # type: ignore[attr-defined]
        return rec

    def iter_records(self, where: str = "", params: Iterable[Any] = (), chunk: int = 1000) -> Iterator[StandardRecord]:
        """Stream records; never more than `chunk` rows are held in memory."""
        cur = self.db.execute(f"SELECT * FROM records {self._w(where)} ORDER BY id", list(params))
        while True:
            rows = cur.fetchmany(chunk)
            if not rows:
                return
            for row in rows:
                yield self._record(row)

    def count(self, where: str = "", params: Iterable[Any] = ()) -> int:
        return self.db.execute(f"SELECT COUNT(*) FROM records {self._w(where)}", list(params)).fetchone()[0]

    def group_counts(self, expr: str, where: str = "") -> dict[str, int]:
        cur = self.db.execute(f"SELECT COALESCE(NULLIF({expr}, ''), 'Unknown') k, COUNT(*) n FROM records "
                              f"{self._w(where)} GROUP BY k ORDER BY n DESC, k")
        return {r["k"]: r["n"] for r in cur}

    def scalar(self, sql: str, params: Iterable[Any] = ()) -> Any:
        return self.db.execute(sql, list(params)).fetchone()[0]

    # ---------------------------------------------------------------- dedup
    def group_duplicates(self, repository_priority: Iterable[str] = (), chunk: int = 5000, log_path: str | Path | None = None) -> list[dict]:
        """Same rules as dedup.group_duplicates, evaluated against the database. Records are annotated, never removed."""
        self.db.execute("DROP TABLE IF EXISTS _dupkeys")
        self.db.execute("CREATE TEMP TABLE _dupkeys (basis TEXT, k TEXT, id INTEGER)")
        self.db.execute("CREATE INDEX _dupkeys_k ON _dupkeys(basis, k)")
        buf = []
        for r in self.iter_records():
            for key in bucket_keys(r):
                buf.append((key[0], "\x1f".join(map(str, key[1:])), r._id, key[2]))
            if len(buf) >= chunk:
                self._flush_keys(buf); buf = []
        self._flush_keys(buf)
        groups = self.db.execute("SELECT basis, k, GROUP_CONCAT(id) ids FROM _dupkeys GROUP BY basis, k "
                                 "HAVING COUNT(DISTINCT id) > 1")
        buckets = (((g["basis"], None, g["k"]), [int(i) for i in g["ids"].split(",")]) for g in groups)
        comps, evidence = resolve_groups(buckets)
        priority = {name: rank for rank, name in enumerate(repository_priority)}
        self.db.execute("UPDATE records SET preferred=0, duplicate_group_id='', duplicate_basis='' "
                        "WHERE in_scope=1 AND (duplicate_group_id != '' OR preferred != 0)")
        log: list[dict] = []
        sink = open(log_path, "w", newline="", encoding="utf-8") if log_path else None
        writer = None
        if sink:
            import csv
            writer = csv.DictWriter(sink, fieldnames=["duplicate_group_id", "repository", "accession", "basis", "group_size", "decision"], delimiter="\t")
            writer.writeheader()
        for ids in comps.values():
            marks = ",".join("?" * len(ids))
            meta = {r["id"]: (r["repository"], r["accession"], r["data_type"] != "raw_reads" or bool((r["file_url"] or "").strip())) for r in
                    self.db.execute(f"SELECT id, repository, accession, data_type, file_url FROM records WHERE id IN ({marks})", ids)}
            gid = group_id((m[0], m[1]) for m in meta.values())
            best = min(ids, key=lambda i: preferred_key(meta[i][0], meta[i][1], priority, meta[i][2]))
            for i in sorted(ids):
                basis = next((k for k in ORDER if k in evidence[i]), "transitive")
                self.db.execute("UPDATE records SET duplicate_group_id=?, duplicate_basis=?, preferred=? WHERE id=?",
                                (gid, basis, int(i == best), i))
                row = {"duplicate_group_id": gid, "repository": meta[i][0], "accession": meta[i][1], "basis": basis,
                       "group_size": len(ids),
                       "decision": "preferred_representative" if i == best else "duplicate_retained_with_provenance"}
                (writer.writerow(row) if writer else log.append(row))
        if sink:
            sink.close()
        self.db.commit()
        self.db.execute("DROP TABLE IF EXISTS _dupkeys")
        return log

    def _flush_keys(self, buf: list) -> None:
        if buf:
            self.db.executemany("INSERT INTO _dupkeys (basis, k, id) VALUES (?, ?, ?)", [(b, k, i) for b, k, i, _ in buf])

    def close(self) -> None:
        self.db.close()

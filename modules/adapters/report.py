"""Per-repository and cross-repository reporting, effective-filter description and the completeness statement.

Everything is computed from the record store (the records of the current search) and the per-adapter search status, so the
numbers in the report are the numbers in the metadata files. Nothing here claims global completeness: a search is complete
only *within the repositories that finished*, and the statement says which those are."""

from __future__ import annotations

from typing import Any

from .base import SearchQuery, active_filters

GRP = "COALESCE(NULLIF(duplicate_group_id,''), repository || ':' || accession || ':' || data_type)"
SAMPLE = "COALESCE(NULLIF(biosample_accession,''), NULLIF(sample_id,''), repository || ':' || accession)"
_MISSING = {
    "country": "country IS NULL OR country = ''",
    "collection_date": "collection_date IS NULL OR collection_date = ''",
    "platform": "(sequencing_platform IS NULL OR sequencing_platform = '') AND (instrument_model IS NULL OR instrument_model = '')",
    "library_strategy": "library_strategy IS NULL OR library_strategy = ''",
    "biosample": "biosample_accession IS NULL OR biosample_accession = ''",
    "bioproject": "bioproject_accession IS NULL OR bioproject_accession = ''",
}


def count_unusable_dates(store, column: str = "collection_date", where: str = "", params=()) -> int:
    """Records whose date is empty or not a usable date ('unknown', 'not collected', ...): the same test the date filter uses."""
    from .dates import parse_date_interval
    cond = f" AND adapter = ?" if where else ""
    n = 0
    for value, c in store.db.execute(f"SELECT {column}, COUNT(*) FROM records WHERE in_scope=1{cond} GROUP BY 1", list(params)):
        if parse_date_interval(value) is None:
            n += c
    return n


_SECRET_KEY = __import__("re").compile(r"(?i)(api[_-]?key|apikey|token|secret|password|passwd|credential|authorization)")


def redact_config(value: Any) -> Any:
    """Copy of a nested options structure with every credential-looking value replaced by '***' (summaries are shared)."""
    if isinstance(value, dict):
        return {k: ("***" if _SECRET_KEY.search(str(k)) and v not in (None, "") else redact_config(v)) for k, v in value.items()}
    if isinstance(value, list):
        return [redact_config(v) for v in value]
    return value


def effective_query(q: SearchQuery) -> dict[str, Any]:
    """The query as it is actually applied: a policy that has nothing to act on is not listed as if it were a filter.
    Adapter options (`extra`) can contain API keys, so they are redacted: this dict is written to the shared summary."""
    d = {k: v for k, v in q.__dict__.items() if v not in (None, [], {}, False)}
    if "extra" in d:
        d["extra"] = redact_config(d["extra"])
    if not (q.collection_start or q.collection_end or q.submission_start or q.submission_end or q.update_start or q.update_end):
        d.pop("missing_dates", None)          # only meaningful with a date range
    if q.countries is None:
        d.pop("missing_geography", None)      # only meaningful with a country selection
    return d


def filter_report(q: SearchQuery, status: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """What each requested filter does, in words, plus what each repository dropped by filter reason."""
    def policy(kind: str, value: str) -> str:
        return f"records with no usable {kind} are {'KEPT' if value == 'include' else 'EXCLUDED'} (policy: {value})"
    out: dict[str, Any] = {"active": active_filters(q), "descriptions": {}}
    d = out["descriptions"]
    for label, start, end in (("collection_date", q.collection_start, q.collection_end),
                              ("submission_date", q.submission_start, q.submission_end),
                              ("last_updated", q.update_start, q.update_end)):
        d[label] = (f"{start or '...'} to {end or '...'}; " + policy("date", q.missing_dates)) if (start or end) else \
            "no filter requested: records are kept whatever their date, including unknown dates (the missing-date policy applies only when a range is set)"
    d["geography"] = (f"{len(q.countries)} countries; " + policy("country", q.missing_geography)) if q.countries is not None else \
        "no filter requested (global): records are kept whatever their country, including unknown country"
    d["platform"] = ", ".join(q.platforms) if q.platforms else "no filter requested"
    d["library_strategy"] = ", ".join(q.library_strategies) if q.library_strategies else "no filter requested"
    out["dropped_by_filter_per_repository"] = {n: st.get("dropped_by_filter", {}) for n, st in status.items() if st.get("dropped_by_filter")}
    return out


def _download_block(store, name: str) -> dict[str, Any]:
    reads = store.count("adapter = ? AND data_type='raw_reads'", [name])
    direct = store.count("adapter = ? AND data_type='raw_reads' AND file_url IS NOT NULL AND file_url != ''", [name])
    by = {r[0]: r[1] for r in store.db.execute(
        "SELECT COALESCE(NULLIF(download_status,''),'NOT_ATTEMPTED'), COUNT(*) FROM records WHERE in_scope=1 AND adapter=? GROUP BY 1", [name])}
    return {"direct_fastq_url": direct, "sra_route_only": reads - direct, "status_counts": by}


def repository_report(store, status: dict[str, dict[str, Any]], q: SearchQuery, repos: list[str], mode: dict[str, Any]) -> dict[str, Any]:
    names = [r[0] for r in store.db.execute("SELECT DISTINCT adapter FROM records WHERE in_scope=1 ORDER BY adapter")]
    for n in status:                                   # repositories that returned nothing still get a row
        if n not in names and status[n].get("status") != "not_applicable":
            names.append(n)
    multi = store.db.execute(
        f"SELECT g, GROUP_CONCAT(DISTINCT a) FROM (SELECT {GRP} g, adapter a FROM records WHERE in_scope=1) GROUP BY g "
        "HAVING COUNT(DISTINCT a) > 1").fetchall()
    shared: dict[str, int] = {}
    overlap: dict[str, int] = {}
    for _g, members in multi:
        mem = sorted(members.split(","))
        for m in mem:
            shared[m] = shared.get(m, 0) + 1
        for i in range(len(mem)):
            for j in range(i + 1, len(mem)):
                key = f"{mem[i]} & {mem[j]}"
                overlap[key] = overlap.get(key, 0) + 1
    per: dict[str, Any] = {}
    for n in names:
        w = "adapter = ?"
        groups = store.scalar(f"SELECT COUNT(DISTINCT {GRP}) FROM records WHERE in_scope=1 AND adapter=?", [n])
        st = status.get(n, {})
        per[n] = {
            "status": st.get("status", "unknown"),
            "discovered": st.get("discovered", st.get("records", 0)),
            "records": store.count(w, [n]),
            "query_discovered": store.count(f"{w} AND COALESCE(discovery_method,'query')='query'", [n]),
            "reconciliation_discovered": store.count(f"{w} AND discovery_method='reconciliation'", [n]),
            "expansion_discovered": store.count(f"{w} AND COALESCE(discovery_method,'query') LIKE '%expansion'", [n]),
            "unique_runs": store.scalar("SELECT COUNT(DISTINCT accession) FROM records WHERE in_scope=1 AND adapter=? AND data_type='raw_reads'", [n]),
            "unique_samples": store.scalar(f"SELECT COUNT(DISTINCT {SAMPLE}) FROM records WHERE in_scope=1 AND adapter=?", [n]),
            "only_in_this_repository": groups - shared.get(n, 0),
            "also_found_in_another_repository": shared.get(n, 0),
            "missing_metadata": {**{k: store.count(f"{w} AND ({cond})", [n]) for k, cond in _MISSING.items()},
                                 "collection_date": count_unusable_dates(store, "collection_date", w, [n])},
            "download": _download_block(store, n),
            "dropped_by_filter": st.get("dropped_by_filter", {}),
            "error": st.get("error", ""),
            "notes": st.get("notes", []),
        }
    total = store.count()
    total_groups = store.scalar(f"SELECT COUNT(DISTINCT {GRP}) FROM records WHERE in_scope=1")
    cross = {
        "records": total,
        "unique_runs": store.scalar(f"SELECT COUNT(DISTINCT {GRP}) FROM records WHERE in_scope=1 AND data_type='raw_reads'"),
        "unique_samples": store.scalar(f"SELECT COUNT(DISTINCT {SAMPLE}) FROM records WHERE in_scope=1"),
        "unique_records_after_dedup": total_groups,
        "duplicate_records": total - total_groups,
        "records_in_one_repository_only": total_groups - len(multi),
        "records_in_two_or_more_repositories": len(multi),
        "overlap_pairs": overlap,
        "note": "Records located by reconciliation or expansion are counted here too (see the 'reconciliation' and "
                "'expanded_discovery' sections for how each record was discovered). A duplicate = the same run/assembly under several repositories (shared accession or identical file checksums). "
                "Several runs of one BioSample are separate runs, not duplicates.",
    }
    return {"per_repository": per, "cross_repository": cross, "completeness": completeness(status, q, repos, mode)}


_DONE = {"succeeded", "succeeded_with_fallback", "no_records"}


def completeness(status: dict[str, dict[str, Any]], q: SearchQuery, repos: list[str], mode: dict[str, Any]) -> dict[str, Any]:
    from .registry import ADAPTERS, applicable

    searched = [n for n, st in status.items() if st.get("status") != "not_applicable"]
    done = [n for n in searched if status[n]["status"] in _DONE]
    incomplete = [n for n in searched if status[n]["status"] in ("incomplete", "failed_partial")]
    failed = [n for n in searched if status[n]["status"] == "failed"]
    not_applicable = [n for n, st in status.items() if st.get("status") == "not_applicable"]
    same_kind = [n for n in applicable(q.data_types) if n not in repos]
    raw = [n for n in searched if getattr(ADAPTERS.get(n), "is_reads", False)]
    c: dict[str, Any] = {"repositories_completed": done, "repositories_incomplete": incomplete, "repositories_failed": failed,
                         "repositories_not_applicable": not_applicable, "applicable_repositories_not_selected": same_kind,
                         "global_completeness_claimed": False}
    if mode.get("mode") == "bounded":
        c["scope"] = "bounded"
        c["statement"] = f"BOUNDED retrieval (max {mode.get('max_results')} per repository): a sample, not a census."
        return c
    parts = []
    if done:
        parts.append(f"Exhaustive retrieval within {', '.join(done)} only (each repository's own index, paged to its end).")
    if incomplete:
        parts.append(f"INCOMPLETE: {', '.join(incomplete)} returned only part of its records.")
    if failed:
        parts.append(f"FAILED: {', '.join(failed)} returned nothing; records found only there are missing.")
    if same_kind:
        parts.append(f"Not searched (applicable but not selected): {', '.join(same_kind)}.")
    if len(raw) == 1 and not incomplete and not failed:
        parts.append("Only one raw-read repository was searched: this is exhaustive within that repository, not across repositories.")
    parts.append("This is not a proof of global completeness: INSDC repositories mirror each other with delays, and records lacking "
                 "searchable metadata (for example no country) cannot be found by a metadata search in any of them.")
    c["scope"] = ("exhaustive_within_completed_repositories" if done and not incomplete and not failed and not same_kind
                  else "partial" if (incomplete or failed) else "exhaustive_within_selected_repositories")
    c["statement"] = " ".join(parts)
    return c

"""Cross-repository accession reconciliation.

A metadata search only finds what a repository's *index* returns for the query (for example ENA's taxon/country fields).
INSDC repositories mirror each other, so a run found in one repository usually exists in the others - but it may be
invisible to their searches (blank organism or country, mirror lag, a different taxonomy assignment). Reconciliation asks
every other applicable repository for the run by accession and records one of three outcomes per (run, repository):

    found           the repository has the run; its own metadata is stored as a separate record
    not_found       the repository was queried successfully and has no such run
    could_not_check the repository could not be queried (blocked, down, unsupported) - this is NOT "not found"

The original search results are never modified: records located this way carry ``discovery_method = 'reconciliation'`` and
a note naming the run they were located from, and every attempt is stored in the ``reconciliation`` table (also written
to reports/reconciliation.tsv). Different runs of one BioSample are never merged: lookups are by RUN accession and only
the requested accession is accepted from a response.
"""

from __future__ import annotations

import logging
from collections import defaultdict
from datetime import datetime, timezone
from typing import Any, Callable

from .base import SearchQuery
from .schema import StandardRecord

log = logging.getLogger("UniversalRetrieval")

FOUND, NOT_FOUND, COULD_NOT_CHECK = "found", "not_found", "could_not_check"
DEFAULTS = {"enabled": True, "repositories": "auto", "max_accessions": None, "batch_size": 40, "chunk_size": 400,
            "cache_days": 7, "max_failed_chunks": 2}


def settings(cfg: dict[str, Any]) -> dict[str, Any]:
    raw = cfg.get("reconciliation", {})
    if isinstance(raw, bool):
        raw = {"enabled": raw}
    s = {**DEFAULTS, **(raw or {})}
    s["enabled"] = str(s["enabled"]).lower() not in ("false", "0", "off", "no")
    return s


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def single_repository_runs(store) -> dict[str, list[str]]:
    """Run accessions that the QUERY found in exactly one repository -> {repository: [accessions]}."""
    rows = store.db.execute(
        "SELECT accession, GROUP_CONCAT(DISTINCT adapter) FROM records WHERE in_scope=1 AND data_type='raw_reads' "
        "AND COALESCE(discovery_method,'query')='query' GROUP BY accession HAVING COUNT(DISTINCT adapter)=1").fetchall()
    out: dict[str, list[str]] = defaultdict(list)
    for accession, adapter in rows:
        out[adapter].append(accession)
    return out


def reconcile(store, query: SearchQuery, cfg: dict[str, Any], searched: dict[str, Any],
              make_adapter: Callable[[str], Any], targets: list[str]) -> dict[str, Any]:
    """Look single-repository runs up in the other raw-read repositories. Returns a summary (also stored in the DB)."""
    s = settings(cfg)
    summary: dict[str, Any] = {"enabled": s["enabled"], "targets": {}, "single_repository_runs": 0, "skipped": ""}
    if not s["enabled"]:
        summary["skipped"] = "reconciliation disabled (reconciliation.enabled: false)"
        return summary
    if "raw_reads" not in query.data_types:
        summary["skipped"] = "reconciliation applies to raw-read repositories only"
        return summary
    by_source = single_repository_runs(store)
    total = sum(len(v) for v in by_source.values())
    summary["single_repository_runs"] = total
    if not total:
        summary["skipped"] = "no run was found in exactly one repository"
        summary["nothing_to_reconcile"] = True        # not a gap: every run was already confirmed by the query itself
        return summary
    cap = s.get("max_accessions")
    if cap and total > int(cap):
        summary["skipped"] = (f"{total} single-repository runs exceed reconciliation.max_accessions={cap}; "
                              "raise it or set it to null to reconcile all of them")
        log.warning(summary["skipped"])
        return summary
    wanted_targets = targets if s["repositories"] in ("auto", None, "") else \
        [t for t in targets if t in {str(x).lower() for x in s["repositories"]}]
    chunk = max(1, int(s["chunk_size"]))
    ttl_days = float(s["cache_days"])
    for target in wanted_targets:
        asked = sorted(a for src, accs in by_source.items() if src != target for a in accs)
        if not asked:
            continue
        source_of = {a: src for src, accs in by_source.items() for a in accs}
        entry = {"asked": len(asked), "found": 0, "not_found": 0, "could_not_check": 0, "error": "",
                 "searched_in_this_run": target in searched, "from_cache": 0, "lookups_sent": 0, "chunks_failed": 0}
        # 1. answers already known from an earlier run (resume): found = kept, not_found = kept for `cache_days`;
        #    could_not_check is never cached, so it is asked again
        todo: list[str] = []
        for a in asked:
            hit = store.cached_reconciliation(source_of[a], a, target)
            if hit and _usable(hit, ttl_days) and (hit["status"] != FOUND or store.rescope_reconciled(
                    target, [x for x in hit["target_accessions"].split(",") if x]) > 0):
                store.touch_reconciliation(source_of[a], a, target)
                entry[hit["status"]] += 1
                entry["from_cache"] += 1
            else:
                todo.append(a)
        store.db.commit()
        # 2. the rest, in chunks; every chunk is stored as soon as it is answered, so a failure or an interruption
        #    later in the run (or in another repository) never loses what was already found
        adapter, consecutive = None, 0
        for k in range(0, len(todo), chunk):
            part = todo[k:k + chunk]
            if consecutive >= int(s["max_failed_chunks"]):          # evidently unavailable: do not keep asking
                result, error = None, entry["error"] or "repository unavailable"
            else:
                try:
                    adapter = adapter or searched.get(target) or make_adapter(target)
                    entry["lookups_sent"] += len(part)
                    result, error = adapter.lookup_accessions(part, query), ""
                except Exception as exc:  # noqa: BLE001 - this chunk could not be asked
                    result, error = None, f"{type(exc).__name__}: {exc}"[:300]
            if result is None:
                consecutive += 1
                entry["chunks_failed"] += 1
                entry["error"] = entry["error"] or error
                log.warning("reconciliation: %s could not be checked for %d run(s): %s", target, len(part), error)
                store.add_reconciliation(_row(source_of[a], a, target, COULD_NOT_CHECK, "", error) for a in part)
                entry["could_not_check"] += len(part)
                continue
            consecutive = 0
            by_acc: dict[str, list[StandardRecord]] = defaultdict(list)
            for rec in result.found:
                by_acc[rec.accession].append(rec)
            new_records: list[StandardRecord] = []
            rows: list[dict[str, Any]] = []
            for a in part:
                src = source_of[a]
                if a in result.failed:
                    rows.append(_row(src, a, target, COULD_NOT_CHECK, "", result.failed[a]))
                    entry["could_not_check"] += 1
                elif a in by_acc:
                    for rec in by_acc[a]:
                        rec.discovery_method = "reconciliation"
                        rec.discovery_detail = f"located by run accession {a}, found by the query in {src}"
                        new_records.append(rec)
                    rows.append(_row(src, a, target, FOUND, ",".join(r.accession for r in by_acc[a]),
                                     "run accession located by lookup"))
                    entry["found"] += 1
                else:
                    rows.append(_row(src, a, target, NOT_FOUND, "", "repository answered; no such run accession"))
                    entry["not_found"] += 1
            store.add_secondary(new_records, target)
            store.add_reconciliation(rows)
            if result.failed and not entry["error"]:
                entry["error"] = next(iter(result.failed.values()), "")
        summary["targets"][target] = entry
        log.info("reconciliation %s: asked %d (%d from cache, %d sent), found %d, not found %d, could not check %d", target,
                 entry["asked"], entry["from_cache"], entry["lookups_sent"], entry["found"], entry["not_found"],
                 entry["could_not_check"])
    pending = sum(e["could_not_check"] for e in summary["targets"].values())
    summary["complete"] = pending == 0
    summary["incomplete_reason"] = "" if pending == 0 else (
        f"{pending} (run, repository) lookup(s) could not be completed: "
        + "; ".join(f"{t}: {e['could_not_check']}" for t, e in summary["targets"].items() if e["could_not_check"]))
    return summary


def _usable(hit, ttl_days: float) -> bool:
    if hit["status"] == COULD_NOT_CHECK:
        return False
    if hit["status"] == FOUND:
        return True
    try:
        age = (datetime.now(timezone.utc) - datetime.fromisoformat(hit["checked_at"])).total_seconds() / 86400
    except (TypeError, ValueError):
        return False
    return age <= ttl_days


def _row(src_repo: str, accession: str, target: str, status: str, target_accessions: str, detail: str) -> dict[str, Any]:
    return {"source_repository": src_repo, "source_accession": accession, "target_repository": target, "status": status,
            "target_accessions": target_accessions, "detail": detail, "checked_at": _now()}


def reconciliation_report(store, recon: dict[str, Any] | None, status: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """The five groups the report must keep apart, from the store (so the numbers match the metadata files)."""
    recon = recon or {"enabled": False}
    q = {r[0]: r[1] for r in store.db.execute(
        "SELECT adapter, COUNT(*) FROM records WHERE in_scope=1 AND COALESCE(discovery_method,'query')='query' GROUP BY 1")}
    r = {r[0]: r[1] for r in store.db.execute(
        "SELECT adapter, COUNT(*) FROM records WHERE in_scope=1 AND discovery_method='reconciliation' GROUP BY 1")}
    per_source: dict[tuple[str, str], dict[str, str]] = defaultdict(dict)
    for src, acc, tgt, st in store.db.execute(
            "SELECT source_repository, source_accession, target_repository, status FROM reconciliation WHERE current=1"):
        per_source[(src, acc)][tgt] = st
    confirmed = not_located = partly = unchecked = 0
    not_located_by_repo: dict[str, int] = defaultdict(int)
    for (src, _acc), tgts in per_source.items():
        states = set(tgts.values())
        if FOUND in states:
            confirmed += 1
        elif states == {NOT_FOUND}:
            not_located += 1
            not_located_by_repo[src] += 1
        elif states == {COULD_NOT_CHECK}:
            unchecked += 1
        else:
            partly += 1
    uncheckable: dict[str, Any] = {}
    for tgt, n, reason in store.db.execute(
            "SELECT target_repository, COUNT(*), MIN(detail) FROM reconciliation WHERE current=1 AND status=? GROUP BY 1", [COULD_NOT_CHECK]):
        uncheckable[tgt] = {"runs_not_checked": n, "reason": reason}
    GRP = "COALESCE(NULLIF(duplicate_group_id,''), repository || ':' || accession || ':' || data_type)"
    multi = store.db.execute(
        f"SELECT SUM(CASE WHEN rec=0 THEN 1 ELSE 0 END), SUM(CASE WHEN rec>0 THEN 1 ELSE 0 END) FROM ("
        f"SELECT SUM(discovery_method='reconciliation') rec FROM records WHERE in_scope=1 AND data_type='raw_reads' "
        f"GROUP BY {GRP} HAVING COUNT(DISTINCT adapter)>1)").fetchone()
    by_query, via_recon = (multi[0] or 0), (multi[1] or 0)
    statement = _statement(recon, confirmed, not_located, partly, unchecked, uncheckable)
    return {
        "enabled": bool(recon.get("enabled")),
        "skipped": recon.get("skipped", ""),
        "single_repository_runs_checked": recon.get("single_repository_runs", 0),
        "query_discovered_records": q,
        "reconciliation_discovered_records": r,
        "confirmed_in_multiple_repositories": {
            "runs_found_in_another_repository_by_lookup": confirmed,
            "groups_found_by_the_query_in_several_repositories": by_query,
            "groups_completed_by_reconciliation": via_recon,
        },
        "not_located_in_other_repositories": {
            "total": not_located, "by_source_repository": dict(not_located_by_repo),
            "meaning": "every other repository that was asked answered, and none has the run",
        },
        "partly_checked": {"runs": partly, "meaning": "not found where asked, but at least one repository could not be checked"},
        "not_checked_at_all": {"runs": unchecked},
        "repositories_that_could_not_be_checked": uncheckable,
        "per_target": recon.get("targets", {}),
        "complete": bool(recon.get("enabled")) and (not recon.get("skipped") or bool(recon.get("nothing_to_reconcile")))
                    and recon.get("complete", True),
        "incomplete_reason": "" if recon.get("nothing_to_reconcile") else (recon.get("skipped") or recon.get("incomplete_reason", "")),
        "lookups_sent": sum(t.get("lookups_sent", 0) for t in recon.get("targets", {}).values()),
        "served_from_cache": sum(t.get("from_cache", 0) for t in recon.get("targets", {}).values()),
        "statement": statement,
    }


def _statement(recon, confirmed, not_located, partly, unchecked, uncheckable) -> str:
    if not recon.get("enabled"):
        return "Reconciliation was not run."
    if recon.get("nothing_to_reconcile"):
        return "Nothing to reconcile: every run was already found in two or more repositories by the query itself."
    if recon.get("skipped"):
        return f"Reconciliation was skipped: {recon['skipped']}."
    parts = [f"{confirmed} run(s) found by the query in one repository were also located in another by accession."]
    if not_located:
        parts.append(f"{not_located} run(s) were not located in any other repository that answered.")
    if uncheckable:
        parts.append("COULD NOT BE CHECKED: " + ", ".join(f"{k} ({v['runs_not_checked']} runs)" for k, v in uncheckable.items())
                     + " - for those repositories nothing can be said about presence or absence.")
    if partly or unchecked:
        parts.append(f"{partly} run(s) were only partly checked and {unchecked} not checked at all.")
    if recon.get("incomplete_reason"):
        parts.append("RECONCILIATION INCOMPLETE: " + recon["incomplete_reason"] + ".")
    return " ".join(parts)

"""Optional expanded discovery (off by default).

A search returns the runs whose *own* metadata matches the query. Related runs - other runs of the same BioProject, or of
the same BioSample - can be relevant without matching it (blank country, a different taxon on the run than on the sample...).
This module retrieves those related runs and CLASSIFIES them locally. It never promotes them silently:

    confirmed                      every active organism/geography criterion is present and satisfied; a record whose taxon is a
                                   DESCENDANT of the queried taxon (per NCBI Taxonomy) counts as satisfying the organism criterion
    unconfirmed_missing_metadata   nothing contradicts the query, but an organism or geography value is missing
    taxonomy_relationship_unverified  the record's taxon differs from the queried one and the hierarchy could not be consulted
                                   (service unavailable, no TaxID, unknown TaxID): neither a match nor a conflict
    unconfirmed_broader_taxon      the record's taxon is an ANCESTOR of the queried one (e.g. genus-level for a species query)
    conflicting_metadata           organism (known to be unrelated in the hierarchy) or country contradicts the query
    outside_filters                another active filter (date, platform, library strategy) is not met

Every record carries ``discovery_method`` (bioproject_expansion / biosample_expansion), ``discovery_detail`` (which seed run
led to it) and ``match_status`` / ``match_detail``. Only ``confirmed`` records are downloaded unless
``expanded_discovery.download`` is set to ``all``. Different runs are never merged; deduplication still groups only identical
run accessions or identical file checksums.
"""

from __future__ import annotations

import logging
from collections import defaultdict
from typing import Any, Callable

from .base import SearchQuery, local_filter_failure
from .schema import StandardRecord

log = logging.getLogger("UniversalRetrieval")

DEFAULTS = {"enabled": False, "scope": ["bioproject", "biosample"], "repositories": "auto", "max_runs": 2000,
            "batch_size": 20, "download": "confirmed"}
STATUSES = ("confirmed", "unconfirmed_missing_metadata", "taxonomy_relationship_unverified", "unconfirmed_broader_taxon",
            "conflicting_metadata", "outside_filters")


def settings(cfg: dict[str, Any]) -> dict[str, Any]:
    raw = cfg.get("expanded_discovery", {})
    if isinstance(raw, bool):
        raw = {"enabled": raw}
    s = {**DEFAULTS, **(raw or {})}
    s["enabled"] = str(s["enabled"]).lower() in ("true", "1", "on", "yes")
    s["scope"] = [x.lower() for x in ([s["scope"]] if isinstance(s["scope"], str) else s["scope"])]
    return s


def _norm(text: str) -> str:
    return " ".join(str(text or "").casefold().replace("_", " ").split())


def classify(rec: StandardRecord, query: SearchQuery, resolver=None, ancestors=None) -> tuple[str, str]:
    """(match_status, explanation) of a record against the query, from the record's own metadata and the taxonomy hierarchy.

    ``ancestors`` = the queried TaxIDs (explicit TaxIDs plus resolved organism names); ``resolver`` = TaxonomyResolver."""
    missing: list[str] = []
    conflict: list[str] = []
    unverified: list[str] = []
    broader: list[str] = []
    notes: list[str] = []
    if query.taxids or query.names:
        wanted_ids = {str(t) for t in (ancestors if ancestors is not None else query.taxids)} | {str(t) for t in query.taxids}
        wanted_names = {_norm(n) for n in query.names}
        have_id, have_name = str(rec.taxid or "").strip(), _norm(rec.pathogen)
        label = f"'{rec.pathogen or '?'}' (taxid {have_id or '?'})"
        if not have_id and not have_name:
            missing.append("organism missing")
        elif (have_id and have_id in wanted_ids) or (have_name and have_name in wanted_names):
            pass
        elif have_id and resolver is not None and wanted_ids:
            rel = resolver.relationship(have_id, wanted_ids)
            if rel in ("same", "descendant"):
                notes.append(f"organism {label} is a descendant taxon of the queried taxon (NCBI Taxonomy)")
            elif rel == "ancestor":
                broader.append(f"organism {label} is broader than the queried taxon")
            elif rel == "unrelated":
                conflict.append(f"organism {label} is not the queried taxon or one of its descendants (NCBI Taxonomy)")
            else:
                why = resolver.unresolved.get(have_id, "hierarchy not available")
                unverified.append(f"organism {label} differs from the query and its relationship could not be checked ({why})")
        else:
            unverified.append(f"organism {label} differs from the query and no taxonomy hierarchy was available to compare")
    if query.countries is not None:
        if not rec.country:
            missing.append("country missing" + (f" (raw value '{rec.country_raw}' not recognised)" if rec.country_raw else ""))
        elif rec.country not in set(query.countries):
            conflict.append(f"country '{rec.country}' is outside the requested geography")
    if conflict:
        return "conflicting_metadata", "; ".join(conflict + unverified + broader + missing)
    other = local_filter_failure(rec, query, skip={"geography"})
    if other and not other.endswith("_missing"):
        return "outside_filters", f"fails filter: {other}"
    if other:
        missing.append(f"{other.replace('_', ' ')}")
    if unverified:
        return "taxonomy_relationship_unverified", "; ".join(unverified + broader + missing)
    if broader:
        return "unconfirmed_broader_taxon", "; ".join(broader + missing)
    if missing:
        return "unconfirmed_missing_metadata", "; ".join(missing)
    return "confirmed", "; ".join(notes) or "every active organism/geography/filter criterion is present and satisfied"


def expand_discovery(store, query: SearchQuery, cfg: dict[str, Any], searched: dict[str, Any],
                     make_adapter: Callable[[str], Any], targets: list[str], resolver=None) -> dict[str, Any]:
    s = settings(cfg)
    summary: dict[str, Any] = {"enabled": True, "scope": s["scope"], "targets": {}, "seeds": {}, "truncated": {}, "failed": {}}
    if "raw_reads" not in query.data_types:
        summary["skipped"] = "expanded discovery applies to raw-read repositories only"
        return summary
    seeds = store.db.execute(
        "SELECT accession, bioproject_accession, biosample_accession FROM records WHERE in_scope=1 AND data_type='raw_reads' "
        "AND COALESCE(discovery_method,'query') IN ('query','reconciliation') ORDER BY id").fetchall()
    projects: dict[str, str] = {}
    samples: dict[str, str] = {}
    for run, project, sample in seeds:
        if project and project.startswith(("PRJ", "ERP", "SRP", "DRP")) and project not in projects:
            projects[project] = run
        if sample and sample not in samples:
            samples[sample] = run
    summary["seeds"] = {"bioprojects": len(projects), "biosamples": len(samples)}
    ancestors = {str(t) for t in query.taxids}
    if resolver is not None and query.names:
        ancestors |= {str(t) for t in resolver.resolve_names(list(query.names)).values()}
    summary["queried_taxids"] = sorted(ancestors)
    summary["limits"] = {}
    wanted_targets = targets if s["repositories"] in ("auto", None, "") else \
        [t for t in targets if t in {str(x).lower() for x in s["repositories"]}]
    for target in wanted_targets:
        entry = {"found": 0, "added": 0, "error": ""}
        try:
            adapter = searched.get(target) or make_adapter(target)
            for kind, seed_map, method in (("bioproject", projects, "bioproject_expansion"),
                                           ("biosample", samples, "biosample_expansion")):
                if kind not in s["scope"] or not seed_map:
                    continue
                res = adapter.expand_accessions(kind, list(seed_map), query, int(s["max_runs"]))
                entry["found"] += len(res.found)
                for acc, why in res.failed.items():
                    summary["failed"].setdefault(target, {})[acc] = why
                for acc, st in res.stats.items():
                    summary["limits"].setdefault(target, {}).setdefault(kind, {})[acc] = st
                for acc, st in res.truncated.items():
                    summary["truncated"].setdefault(target, {})[acc] = {"kind": kind, **st}
                if resolver is not None:
                    resolver.prefetch([r.taxid for r in res.found if r.taxid])
                new: list[StandardRecord] = []
                for rec in res.found:
                    owner = rec.bioproject_accession if kind == "bioproject" else rec.biosample_accession
                    seed_run = seed_map.get(owner, "")
                    rec.discovery_method = method
                    rec.discovery_detail = f"another run of {kind} {owner}" + (
                        f"; seed: query-discovered run {seed_run}" if seed_run else "")
                    capped = res.truncated.get(owner) or next(
                        (res.truncated[a] for a in res.truncated if len(res.truncated) == 1 and not owner), None)
                    if capped:
                        rec.discovery_detail += (f"; {kind} was cut at max_runs={s['max_runs']} "
                                                 f"(repository reports {capped.get('reported_total', 'an unknown number of')} runs): "
                                                 "this run is among those retained, others were not retrieved")
                    rec.match_status, rec.match_detail = classify(rec, query, resolver, ancestors)
                    new.append(rec)
                entry["added"] += store.add_secondary(new, target)
        except Exception as exc:  # noqa: BLE001 - this repository could not be expanded; others continue
            entry["error"] = f"{type(exc).__name__}: {exc}"[:300]
            log.warning("expanded discovery: %s could not be expanded: %s", target, entry["error"])
        summary["targets"][target] = entry
    return summary


def _limit_totals(summary: dict[str, Any]) -> dict[str, Any]:
    tot = {"reported_total": 0, "retrieved": 0, "retained": 0, "excluded_by_cap": 0, "unknown_totals": 0, "accessions": 0}
    for kinds in summary.get("limits", {}).values():
        for stats in kinds.values():
            for st in stats.values():
                tot["accessions"] += 1
                tot["retrieved"] += st["retrieved"]
                tot["retained"] += st["retained"]
                if st["reported_total"] is None:
                    tot["unknown_totals"] += 1
                else:
                    tot["reported_total"] += st["reported_total"]
                tot["excluded_by_cap"] += st["excluded_by_cap"] or 0
    return tot


def expansion_complete(summary: dict[str, Any] | None) -> bool:
    """Exhaustive only if nothing was capped, nothing failed and every repository could be expanded."""
    if not summary or not summary.get("enabled"):
        return False
    return not (summary.get("truncated") or summary.get("failed") or summary.get("skipped") or summary.get("error")
                or any(t.get("error") for t in summary.get("targets", {}).values()))


def expansion_report(store, summary: dict[str, Any] | None) -> dict[str, Any]:
    summary = summary or {"enabled": False}
    if not summary.get("enabled"):
        return {"enabled": False, "statement": "Expanded discovery was not requested (off by default)."}
    by_method = {r[0]: r[1] for r in store.db.execute(
        "SELECT COALESCE(discovery_method,'query'), COUNT(*) FROM records WHERE in_scope=1 GROUP BY 1")}
    by_status = {r[0]: r[1] for r in store.db.execute(
        "SELECT match_status, COUNT(*) FROM records WHERE in_scope=1 AND COALESCE(discovery_method,'query') "
        "LIKE '%expansion' GROUP BY 1")}
    complete = expansion_complete(summary)
    totals = _limit_totals(summary)
    problems = []
    if summary.get("truncated"):
        responsible = sorted({f"{v['kind']} {a} ({t})" for t, d in summary["truncated"].items() for a, v in d.items()})
        problems.append(f"NOT EXHAUSTIVE: {len(responsible)} project(s)/sample(s) exceeded expanded_discovery.max_runs and were cut at the cap "
                        f"({totals['excluded_by_cap']} reported runs excluded"
                        + (f", plus an unknown number for {totals['unknown_totals']} with no reported total" if totals["unknown_totals"] else "")
                        + "): " + ", ".join(responsible[:10]) + (" ..." if len(responsible) > 10 else ""))
    if summary.get("failed"):
        problems.append("some projects/samples could not be expanded (see failed), so the expansion is incomplete")
    errors = {t: e["error"] for t, e in summary.get("targets", {}).items() if e.get("error")}
    if errors:
        problems.append("repositories that could not be expanded: " + ", ".join(errors))
    unconfirmed = sum(n for k, n in by_status.items() if k != "confirmed")
    statement = (f"{sum(n for k, n in by_method.items() if k.endswith('expansion'))} record(s) were added by expansion; "
                 f"{by_status.get('confirmed', 0)} confirmed, {unconfirmed} NOT confirmed (missing, unverifiable, broader, conflicting or "
                 "out-of-filter metadata) and not downloaded by default. "
                 + (" ".join(problems) if problems else "Pagination completed for every project/sample: expansion is exhaustive for the seeds that were expanded.")).strip()
    return {"enabled": True, "exhaustive": complete, "scope": summary.get("scope"), "seeds": summary.get("seeds"),
            "queried_taxids": summary.get("queried_taxids", []),
            "records_by_discovery_method": by_method, "expanded_records_by_match_status": by_status,
            "run_counts": totals, "limits_per_accession": summary.get("limits", {}),
            "per_target": summary.get("targets", {}), "truncated": summary.get("truncated", {}),
            "failed": summary.get("failed", {}), "statement": statement}

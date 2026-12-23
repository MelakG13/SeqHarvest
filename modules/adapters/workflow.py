"""`genomes` command: search -> standardize -> deduplicate -> report -> (optional) download."""

from __future__ import annotations

import argparse
import csv
import json
import logging
import os
import shutil
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml

from .base import LOCAL, TRUST_REMOTE, UNSUPPORTED, SearchQuery, active_filters, local_filter_failure
from .. import output_paths, resources
from .store import RecordStore
from .registry import ADAPTERS, applicable, canonical, expand_repositories, get_adapter
from .expand import expansion_report
from .reconcile import reconcile, reconciliation_report
from .report import count_unusable_dates, effective_query, filter_report, repository_report
from .schema import StandardRecord

from ..logger_setup import RedactingFormatter, redact_secrets

log = logging.getLogger("UniversalRetrieval")

DEFAULT_PRIORITY = ["NCBI_Virus", "NCBI_Datasets", "Pathoplexus", "BV-BRC", "ENA", "NCBI_SRA", "DDBJ", "NCBI"]


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="pipeline.py genomes", description="Retrieve genomes/assemblies and metadata from public repositories.")
    p.add_argument("--config", default=None, help="YAML config (command-line options override it).")
    p.add_argument("--organism", action="append", dest="names", help="Scientific name (repeatable).")
    p.add_argument("--taxid", action="append", type=int, dest="taxids", help="NCBI TaxID, any rank (repeatable).")
    p.add_argument("--repository", action="append", dest="repositories", help="Repository to search (repeatable or comma-separated): "
                   f"{', '.join(applicable())}; 'reads' = ena+ncbi_sra+ddbj; 'all' (default) or 'auto' = every applicable repository. "
                   "Raw reads: ena, ncbi_sra, ddbj, any combination.")
    p.add_argument("--data-type", action="append", dest="data_types", choices=["genome", "assembly", "metadata", "raw_reads"])
    p.add_argument("--country", action="append", dest="countries")
    p.add_argument("--continent", action="append", dest="continents")
    p.add_argument("--region", action="append", dest="regions")
    p.add_argument("--global", action="store_true", dest="global_scope", help="No geographic restriction.")
    p.add_argument("--collection-start"); p.add_argument("--collection-end")
    p.add_argument("--submission-start"); p.add_argument("--submission-end")
    p.add_argument("--host", action="append", dest="hosts")
    p.add_argument("--isolation-source", action="append", dest="isolation_sources")
    p.add_argument("--min-genome-length", type=int); p.add_argument("--max-genome-length", type=int)
    p.add_argument("--assembly-level", action="append", dest="assembly_levels")
    p.add_argument("--refseq-only", action="store_true")
    p.add_argument("--library-strategy", action="append", dest="library_strategies", help="e.g. WGS, RNA-Seq, AMPLICON (repeatable; default any).")
    p.add_argument("--platform", action="append", dest="platforms", help="e.g. ILLUMINA, OXFORD_NANOPORE, PACBIO_SMRT (repeatable).")
    p.add_argument("--read-source", action="append", dest="read_sources", choices=["ENA", "NCBI", "NCBI_SRA", "DDBJ"], type=str.upper,
                   help="Restrict the raw-read repositories to these (alias of --repository ena/ncbi_sra/ddbj). Default: every applicable one.")
    p.add_argument("--reconcile", choices=["on", "off"], help="Look runs found in only one repository up by accession in the other raw-read "
                   "repositories (default on; results are kept apart from the search results).")
    p.add_argument("--expand-discovery", action="store_true", help="OPTIONAL: also retrieve the other runs of the BioProjects/BioSamples "
                   "the search found, and classify their metadata locally (provenance is recorded; off by default).")
    p.add_argument("--verify-on-resume", choices=["none", "exists", "size", "checksum"], help="How files already marked DOWNLOADED are "
                   "re-checked on a restart (default checksum: md5 of every file; size = cheaper, cannot see same-size corruption).")
    p.add_argument("--strict", action="store_true", help="Exit non-zero if any repository failed (default: only if every repository failed).")
    p.add_argument("--ncbi-history", choices=["auto", "true", "false"], help="Entrez history: auto (default; falls back to history-free UID paging), true, false.")
    p.add_argument("--ena-lookup-batch-size", type=int)
    p.add_argument("--ena-country-prefilter", choices=["true", "false", "auto"],
                   help="ask ENA to return only runs whose country matches (much faster for a continent or country; auto = bounded searches only). "
                        "Runs ENA holds no country for are then not seen unless a publication-evidence file is used with false.")
    p.add_argument("--country-chunk-size", type=int, help="countries per ENA request when the pre-filter is on (default 6)")
    p.add_argument("--exclude-accession", action="append", dest="exclude_accessions",
                   help="Leave these run/assembly accessions out (repeatable or comma-separated); listed in the summary as user exclusions.")
    p.add_argument("--accession", action="append", dest="accessions", help="Keep only these accessions after search (small controlled downloads, re-tries).")
    p.add_argument("--max-results", type=int)
    p.add_argument("--output-dir")
    p.add_argument("--threads", type=int, help="Same as --download-threads.")
    p.add_argument("--conversion-threads", type=int, help="Same as --threads-per-process.")
    resources.add_arguments(p)
    p.add_argument("--metadata-only", action="store_true", help="Search and write metadata; download nothing.")
    p.add_argument("--dry-run", action="store_true", help="Show the filter plan and counts only; write nothing.")
    p.add_argument("--include-duplicates", action="store_true", help="Also download duplicate copies (default: preferred representative only).")
    p.add_argument("--yes", action="store_true", help="Confirm the download.")
    p.add_argument("--verbose", action="store_true")
    return p


def load_config(args: argparse.Namespace) -> dict[str, Any]:
    cfg: dict[str, Any] = {}
    if args.config:
        with open(args.config, encoding="utf-8") as fh:
            cfg = yaml.safe_load(fh) or {}
    for key in ("ncbi", "organism", "geography", "filters", "search", "output", "download", "dates", "date_filter", "adapters"):
        cfg.setdefault(key, {})
    cfg["ncbi"]["email"] = os.environ.get("NCBI_EMAIL", cfg["ncbi"].get("email", ""))
    key = os.environ.get("NCBI_API_KEY", cfg["ncbi"].get("api_key", ""))
    if key:
        cfg["adapters"].setdefault("ncbi_datasets", {})["api_key"] = key
    if args.names:
        cfg["organism"]["names"] = args.names
    if args.taxids:
        cfg["organism"]["taxids"] = args.taxids
    if args.repositories:
        cfg["repositories"] = args.repositories
    if args.data_types:
        cfg["data_types"] = args.data_types
    geo = cfg["geography"]
    if args.global_scope:
        cfg["geography"] = {"scope": "global"}
    else:
        if args.countries: geo["countries"] = args.countries
        if args.continents: geo["continents"] = args.continents
        if args.regions: geo["regions"] = args.regions
    flt = cfg["filters"]
    for attr, key in (("hosts", "host"), ("isolation_sources", "isolation_source"), ("assembly_levels", "assembly_level")):
        if getattr(args, attr):
            flt[key] = getattr(args, attr)
    for attr in ("min_genome_length", "max_genome_length"):
        if getattr(args, attr) is not None:
            flt[attr] = getattr(args, attr)
    if args.refseq_only: flt["refseq_only"] = True
    for attr, block, key in (("collection_start", "collection_date", "start"), ("collection_end", "collection_date", "end"),
                             ("submission_start", "submission_date", "start"), ("submission_end", "submission_date", "end")):
        if getattr(args, attr):
            cfg["dates"].setdefault(block, {})[key] = getattr(args, attr)
    if args.max_results is not None: cfg["search"]["max_results"] = args.max_results
    if args.library_strategies: cfg["search"]["library_strategies"] = args.library_strategies; cfg["search"].pop("library_strategy", None)
    if args.strict: cfg["strict"] = True
    if args.ncbi_history: cfg["search"]["ncbi_history"] = args.ncbi_history
    if args.verify_on_resume: cfg.setdefault("download", {})["verify_on_resume"] = args.verify_on_resume
    if args.reconcile: cfg.setdefault("reconciliation", {})["enabled"] = args.reconcile == "on"
    if args.expand_discovery: cfg.setdefault("expanded_discovery", {})["enabled"] = True
    if args.accessions: cfg["accessions"] = args.accessions
    if args.exclude_accessions:
        cfg["exclude_accessions"] = [a.strip() for item in args.exclude_accessions for a in str(item).split(",") if a.strip()]
    if args.read_sources: cfg["read_sources"] = [canonical(x) for x in args.read_sources]
    if args.platforms: cfg["search"]["platforms"] = args.platforms
    if args.ena_lookup_batch_size: cfg["search"]["ena_lookup_batch_size"] = args.ena_lookup_batch_size
    if args.ena_country_prefilter: cfg["search"]["ena_country_prefilter"] = args.ena_country_prefilter
    if args.country_chunk_size: cfg["search"]["country_chunk_size"] = args.country_chunk_size
    output_paths.apply(cfg, args.output_dir)
    resources.apply_aliases(args)
    cfg["resources_cli"] = {k: getattr(args, k) for k in resources.ENV_VARS if getattr(args, k, None) is not None}
    return cfg


def selected_repositories(cfg: dict[str, Any]) -> list[str]:
    """Repositories to search: `all` (default), `auto`, names, comma lists, groups; `read_sources` restricts the raw-read ones."""
    repos = expand_repositories(cfg.get("repositories"), cfg.get("data_types"))
    only = {canonical(x) for x in (cfg.get("read_sources") or [])}
    if only:
        repos = [r for r in repos if not getattr(ADAPTERS.get(r), "is_reads", False) or r in only]
    return repos


def _is_reads(ad) -> bool:
    return bool(getattr(ad, "is_reads", False)) or getattr(ad, "name", "") == "reads"


def retrieval_mode(query: SearchQuery) -> dict[str, Any]:
    """State plainly what kind of retrieval this is; a bounded search is never presented as complete."""
    if query.max_results:
        return {"mode": "bounded", "max_results": query.max_results, "complete": False,
                "note": (f"BOUNDED: stops after {query.max_results} records per repository, in repository order. "
                         "Not a census; remove --max-results for an exhaustive retrieval.")}
    return {"mode": "exhaustive", "max_results": None, "complete": True,
            "note": "EXHAUSTIVE: every record the repositories return for the query is retrieved by paging; "
                    "a repository that cannot complete is reported as failed/failed_partial, never silently truncated."}


def run(cfg: dict[str, Any], metadata_only: bool = False, dry_run: bool = False, yes: bool = False,
        include_duplicates: bool = False) -> int:
    query = SearchQuery.from_config(cfg)
    if not query.data_types:
        log.error("No data_types requested; nothing to do.")
        return 2
    out = Path(cfg.get("output", {}).get("base_dir") or output_paths.resolve_output_dir())
    rplan = resources.resolve(cfg, None, out_dir=out)
    monitor = resources.UsageMonitor(out)
    print("\n".join(resources.summary_lines(rplan)))
    explicit = bool(cfg.get("repositories")) and [str(r).lower() for r in cfg["repositories"]] not in (["all"], ["auto"])
    repos = selected_repositories(cfg)

    adapters, plan = [], {}
    for name in repos:
        ad = get_adapter(name, cfg.get("adapters"), cfg.get("ncbi", {}).get("email", ""))
        if not set(query.data_types) & set(ad.supported_data_types):
            if explicit:
                log.warning("%s provides %s, not the requested %s; skipped", name, list(ad.supported_data_types), query.data_types)
            continue
        ad.configure(cfg, out / "raw_reads" if _is_reads(ad) else out)
        adapters.append(ad)
        plan[name] = ad.explain(query)
    mode = retrieval_mode(query)
    print("Filter plan (remote = applied by the repository, local = applied after retrieval, unsupported = ignored by it):")
    print(json.dumps({"active_filters": active_filters(query), "retrieval_mode": mode, "per_repository": plan}, indent=2))
    if not mode["complete"]:
        log.warning(mode["note"])

    # Every record is written to a SQLite store as it is discovered: memory stays flat for millions of
    # records, an interrupted run keeps what it found, and a restart resumes downloads from stored state.
    store = RecordStore(":memory:" if dry_run else out / "database" / "records.sqlite", cache_bytes=rplan.store_cache_bytes)
    try:
        return _run_store(cfg, query, adapters, repos, mode, store, out, metadata_only or dry_run, yes, include_duplicates,
                          dry_run, rplan, monitor)
    finally:
        store.close()


def _run_store(cfg, query, adapters, repos, mode, store: RecordStore, out: Path, metadata_only: bool, yes: bool,
               include_duplicates: bool, dry_run: bool = False, plan=None, monitor=None) -> int:
    errors: dict[str, str] = {}
    status: dict[str, dict[str, Any]] = {}
    store.begin_search()
    for ad in adapters:
        n = 0                                           # records the repository returned
        dropped: Counter = Counter()                    # ... of which removed by the shared safety-net filter, by reason
        skip = _safety_net_skip(ad, query)
        def counted():
            nonlocal n
            for rec in ad.search(query):
                n += 1
                why = local_filter_failure(rec, query, skip)
                if why:
                    dropped[why] += 1
                    continue
                yield rec
        try:
            store.add_many(counted(), ad.name)
            kept = n - sum(dropped.values())
            incomplete = any("INCOMPLETE" in x for x in ad.notes)
            state = ("no_records" if kept == 0 else "succeeded_with_fallback" if ad.notes else "succeeded")
            if incomplete:
                state = "incomplete"
            status[ad.name] = {"status": state, "discovered": n, "records": kept, "dropped_by_filter": dict(dropped),
                               "notes": list(ad.notes)}
            log.info("%s: %s (%d records, %d dropped by filters)", ad.name, state, kept, sum(dropped.values()))
        except Exception as exc:  # one repository's failure never ends the search; it is reported, not hidden
            store.db.commit()
            msg = redact_secrets(f"{type(exc).__name__}: {exc}")
            errors[ad.name] = msg
            kept = n - sum(dropped.values())
            status[ad.name] = {"status": "failed" if n == 0 else "failed_partial", "discovered": n, "records": kept,
                               "dropped_by_filter": dict(dropped), "error": msg, "notes": list(ad.notes)}
            log.error("%s search failed after %d records: %s", ad.name, n, msg)
    for name in repos_skipped(repos, adapters):
        status.setdefault(name, {"status": "not_applicable", "records": 0,
                                 "notes": ["repository does not serve the requested data types"]})
    if cfg.get("accessions"):
        wanted = {str(a) for a in cfg["accessions"]}
        store.keep_only_accessions(wanted)
        found = {r["accession"] for r in store.db.execute("SELECT accession FROM records WHERE in_scope=1")}
        if wanted - found:
            log.warning("Requested accessions not found by this search: %s", sorted(wanted - found))
    store.excluded_accessions = {}
    if cfg.get("exclude_accessions"):
        drop = {str(a) for a in cfg["exclude_accessions"]}
        present = {r["accession"] for r in store.db.execute("SELECT accession FROM records WHERE in_scope=1")}
        store.drop_accessions(drop)
        store.excluded_accessions = {a: ("excluded by --exclude-accession" if a in present else "requested, but not in this search") for a in sorted(drop)}
        log.info("User exclusions: %d accessions left out (%d were in the search)", len(drop), len(drop & present))
    store.reconciliation_summary = _reconcile(cfg, query, adapters, store, out)
    store.expansion_summary = _expand(cfg, query, adapters, store, out)
    priority = cfg.get("repository_priority") or DEFAULT_PRIORITY
    if plan is not None:
        est = resources.estimate_dedup_memory(store.count())
        if est > plan.memory_usable * 0.5:
            msg = (f"Grouping {store.count():,} records can need up to ~{resources.format_bytes(est)} of memory "
                   f"(budget {resources.format_bytes(plan.memory_usable)}); raise --max-memory or narrow the search.")
            log.warning(msg)
            plan.warnings.append(msg)
    usage = lambda: monitor.report() if monitor else None
    if dry_run:                                     # counts only: nothing is written
        dup_log = store.group_duplicates(priority)
        dry = summarize(store, errors, query, repos, status, mode, plan, usage())
        print_repository_status(status, dry)
        print(json.dumps(dry, indent=2))
        return _exit_code(errors, store.count(), cfg)
    (out / "reports").mkdir(parents=True, exist_ok=True)
    dup_path = out / "reports" / "deduplication_decisions.tsv"
    dup_log = store.group_duplicates(priority, log_path=dup_path)    # streamed to disk, not held in memory
    summary = summarize(store, errors, query, repos, status, mode, plan, usage())
    print_repository_status(status, summary)
    print(json.dumps(summary, indent=2))

    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    total = store.count()
    write_outputs(out, store, dup_log, summary, stamp)
    if metadata_only or not total:
        return _exit_code(errors, total, cfg)
    if not yes:
        print(f"\nEstimated: {summary['estimated_total_bases']:,} genome bases, {summary['estimated_download_bytes']/1e9:.2f} GB of reads. Re-run with --yes to download.")
        return 0
    rc = download_all(store, adapters, out, int(cfg.get("download", {}).get("threads", 4)), include_duplicates,
                      float(cfg.get("download", {}).get("min_free_gb", 1.0)), plan=plan,
                      tmp_dir=cfg.get("download", {}).get("temp_dir"),
                      assumed_run_bytes=int(float(cfg.get("download", {}).get("assumed_run_gb", 2)) * resources.GB),
                      verify_on_resume=str(cfg.get("download", {}).get("verify_on_resume", "checksum")),
                      download_unconfirmed=str((cfg.get("expanded_discovery") or {}).get("download", "confirmed")).lower() == "all"
                      if isinstance(cfg.get("expanded_discovery"), dict) else False)
    if rc:
        return rc
    fingerprint_downloaded(store)
    dup_log = store.group_duplicates(priority, log_path=dup_path)
    write_outputs(out, store, dup_log, summarize(store, errors, query, repos, status, mode, plan, usage()), stamp)
    return 1 if store.count("download_status LIKE 'FAILED%'") else 0


def _exit_code(errors, n_records, cfg) -> int:
    if errors and (cfg.get("strict") or not n_records):
        return 1
    return 0


def _make_adapter_factory(cfg, out: Path):
    def make(name: str):
        ad = get_adapter(name, cfg.get("adapters"), cfg.get("ncbi", {}).get("email", ""))
        ad.configure(cfg, out / "raw_reads")
        return ad
    return make


def _reconcile(cfg, query, adapters, store: RecordStore, out: Path) -> dict[str, Any]:
    """Accession reconciliation of runs found in only one repository (see reconcile.py). Never raises: a failure is reported."""
    targets = [n for n in applicable(query.data_types) if getattr(ADAPTERS[n], "is_reads", False)]
    try:
        return reconcile(store, query, cfg, {a.name: a for a in adapters}, _make_adapter_factory(cfg, out), targets)
    except Exception as exc:  # noqa: BLE001
        log.error("reconciliation failed: %s: %s", type(exc).__name__, exc)
        return {"enabled": True, "skipped": f"reconciliation failed: {type(exc).__name__}: {redact_secrets(str(exc))}", "targets": {}}


def _expand(cfg, query, adapters, store: RecordStore, out: Path) -> dict[str, Any]:
    from .expand import expand_discovery, settings as expansion_settings
    if not expansion_settings(cfg)["enabled"]:
        return {"enabled": False}
    targets = [n for n in applicable(query.data_types) if getattr(ADAPTERS[n], "is_reads", False)]
    try:
        from .taxonomy import build_resolver
        return expand_discovery(store, query, cfg, {a.name: a for a in adapters}, _make_adapter_factory(cfg, out), targets,
                                resolver=build_resolver(cfg, out))
    except Exception as exc:  # noqa: BLE001
        log.error("expanded discovery failed: %s: %s", type(exc).__name__, exc)
        return {"enabled": True, "error": f"{type(exc).__name__}: {redact_secrets(str(exc))}"}


def _safety_net_skip(ad, query: SearchQuery) -> set[str]:
    """Filters the shared post-search check does not re-apply for this adapter: those it cannot evaluate (UNSUPPORTED) and
    those whose remote answer is trusted by design (base.TRUST_REMOTE)."""
    caps = getattr(ad, "capabilities", {}) or {}
    return set(TRUST_REMOTE) | {k for k in active_filters(query) if caps.get(k, LOCAL) == UNSUPPORTED}


def print_repository_status(status: dict[str, dict[str, Any]], report: dict[str, Any] | None = None) -> None:
    print("\nRepository status:")
    for name, st in status.items():
        detail = st.get("error") or "; ".join(st.get("notes", []))
        print(f"  {name:<14} {st['status']:<24} {st['records']:>7} records  {detail}"[:240])
    if not report:
        return
    per = report.get("per_repository", {})
    if per:
        print("\nPer repository (records / unique runs / unique samples / only here / FASTQ direct / SRA route only):")
        for name, r in per.items():
            print(f"  {name:<14} {r['records']:>7} {r['unique_runs']:>7} {r['unique_samples']:>7} {r['only_in_this_repository']:>7} "
                  f"{r['download']['direct_fastq_url']:>7} {r['download']['sra_route_only']:>7}")
    rec = report.get("reconciliation", {})
    if rec:
        print("\nReconciliation: " + rec.get("statement", ""))
    ex = report.get("expanded_discovery", {})
    if ex.get("enabled"):
        print("Expanded discovery: " + ex.get("statement", ""))
    c = report.get("cross_repository", {})
    if c:
        print(f"\nAcross repositories: {c['unique_runs']} unique runs, {c['unique_samples']} unique samples, "
              f"{c['duplicate_records']} duplicate records, {c['records_in_one_repository_only']} only in one repository.")
    print("\nCompleteness: " + report.get("completeness", {}).get("statement", ""))


def repos_skipped(repos, adapters) -> list[str]:
    ran = {a.name for a in adapters}
    return [r for r in (repos or []) if r not in ran]


_TODO = "(download_status IS NULL OR download_status != 'DOWNLOADED' OR file_path IS NULL OR file_path = '')"
_PERSIST = ("file_path", "file_size", "checksum", "download_status", "file_sha256", "sequence_sha256",
            "sequence_sha256_normalized")


def verify_downloads(store: RecordStore, verify: str = "checksum") -> tuple[list[int], dict[str, Any]]:
    """Check records marked DOWNLOADED against the disk. Returns (ids to download again, what was verified and how).

    verify = none      trust the recorded status
             exists    every file is still there
             size      ... and the total byte size equals the recorded size (cheap; cannot see a same-size change such as a
                       flipped bit, bit rot or a partial overwrite)
             checksum  ... and the md5 of every file equals the md5 recorded when it was downloaded and validated (reads every
                       byte again, about 0.5 GB/s per disk; default)
    Files without a recorded md5 (genomes, runs converted through the SRA Toolkit before checksums were recorded) cannot be
    checked by content; they are counted as `content_not_verifiable` and never reported as verified."""
    verify = str(verify or "checksum").lower()
    if verify not in ("none", "exists", "size", "checksum"):
        raise ValueError("download.verify_on_resume must be none, exists, size or checksum")
    bad: list[int] = []
    rep = {"mode": verify, "records_marked_downloaded": 0, "missing": 0, "size_mismatch": 0, "checksum_mismatch": 0,
           "verified_by_checksum": 0, "verified_by_size_only": 0, "content_not_verifiable": 0, "requeued": 0}
    rows = store.db.execute("SELECT id, data_type, file_path, file_size, checksum FROM records WHERE in_scope=1 "
                            "AND download_status='DOWNLOADED' AND file_path != ''").fetchall()
    rep["records_marked_downloaded"] = len(rows)
    for row in rows:
        parts = [Path(x) for x in str(row["file_path"]).split(";") if x]
        if verify == "none":
            continue
        if not all(p.exists() for p in parts):
            rep["missing"] += 1
            bad.append(row["id"]); continue
        if verify == "exists" or row["data_type"] != "raw_reads":
            continue
        try:
            recorded = [c.replace("md5:", "") for c in str(row["checksum"] or "").split(";") if c]
            if row["file_size"] and recorded and sum(p.stat().st_size for p in parts) != int(row["file_size"]):
                log.warning("%s: size on disk differs from the recorded size", parts[0].name)
                rep["size_mismatch"] += 1
                bad.append(row["id"]); continue
            if verify == "checksum":
                from ..fastq_download import _md5
                if len(recorded) != len(parts):
                    rep["content_not_verifiable"] += 1
                elif any(_md5(p) != c for p, c in zip(parts, recorded)):
                    log.warning("%s: checksum differs from the recorded checksum", parts[0].name)
                    rep["checksum_mismatch"] += 1
                    bad.append(row["id"])
                else:
                    rep["verified_by_checksum"] += 1
            elif recorded:
                rep["verified_by_size_only"] += 1
            else:
                rep["content_not_verifiable"] += 1
        except OSError:
            rep["missing"] += 1
            bad.append(row["id"])
    rep["requeued"] = len(bad)
    if verify == "size":
        rep["note"] = "SIZE ONLY: file contents were not re-hashed; a same-size corruption would not be detected"
    elif verify in ("none", "exists"):
        rep["note"] = f"{verify}: file contents were not verified on resume"
    return bad, rep


def find_invalid_downloads(store: RecordStore, verify: str = "checksum") -> list[int]:
    return verify_downloads(store, verify)[0]


def download_all(store: RecordStore, adapters, out: Path, threads: int, include_duplicates: bool,
                 min_free_gb: float = 1.0, chunk: int = 200, plan=None, tmp_dir=None,
                 assumed_run_bytes: int = 2 * resources.GB, download_unconfirmed: bool = False,
                 verify_on_resume: str = "checksum") -> int:
    """Download the preferred representative of every duplicate group (or all with include_duplicates).

    Restart-safe: status is persisted after every chunk; finished downloads (file still on disk) are skipped,
    FAILED/interrupted ones are retried. A disk-space preflight (final files + SRA conversion scratch space)
    refuses to start a download that cannot fit, and the number of simultaneous conversions is reduced to what the
    scratch space can hold."""
    by_name = {a.name: a for a in adapters}
    lost, store.resume_verification = verify_downloads(store, verify_on_resume)
    for i in lost:  # recorded as downloaded, but the file is gone, truncated or altered: fetch again (the manager quarantines it)
        store.update(i, download_status="NOT_ATTEMPTED", file_path="")
    if lost:
        log.warning("%d previously downloaded file(s) are missing or failed the %s check and will be downloaded again "
                    "(invalid files are preserved with an .invalid suffix, not deleted)", len(lost), verify_on_resume)
    skip_dup = "" if include_duplicates else " AND (duplicate_group_id = '' OR duplicate_group_id IS NULL OR preferred = 1)"
    if not download_unconfirmed:
        # records added by expanded discovery whose organism/geography could not be confirmed are listed, not downloaded
        skip_dup += " AND (match_status IS NULL OR match_status IN ('', 'confirmed'))"
        store.db.execute("UPDATE records SET download_status='NOT_DOWNLOADED_UNCONFIRMED' WHERE in_scope=1 AND match_status NOT IN ('', 'confirmed') "
                         "AND match_status IS NOT NULL AND (download_status IS NULL OR download_status IN ('', 'NOT_ATTEMPTED'))")
        store.db.commit()
    todo_sql = f"FROM records WHERE in_scope=1 AND data_type='raw_reads' AND {_TODO}{skip_dup}"
    known = store.scalar(f"SELECT COALESCE(SUM(file_size),0) {todo_sql} AND file_size > 0")
    unknown_n = store.scalar(f"SELECT COUNT(*) {todo_sql} AND (file_size IS NULL OR file_size = 0)")
    largest = max(store.scalar(f"SELECT COALESCE(MAX(file_size),0) {todo_sql}"), assumed_run_bytes if unknown_n else 0)
    need = known + unknown_n * assumed_run_bytes // 2          # unknown sizes (NCBI SRA rows): estimate, stated as such
    out.mkdir(parents=True, exist_ok=True)
    conversions = max(1, plan.max_processes if plan else threads)
    tmp_bytes = resources.sra_tmp_bytes(largest, min(conversions, max(1, unknown_n))) if unknown_n else 0
    check = resources.disk_preflight(need, tmp_bytes, out, tmp_dir or (out / "tmp"), min_free_gb)
    if not check.ok:
        for m in check.messages:
            log.error(m)
        log.error("Nothing downloaded. Free space, choose another --output-dir / download.temp_dir, or narrow the selection.")
        return 3
    if unknown_n and tmp_bytes:
        free_tmp = resources.detect([tmp_dir or out]).disk_free.get(str(tmp_dir or out), 0)
        fit = resources.conversions_that_fit(free_tmp - need, largest, conversions)
        if fit < conversions:
            log.warning("Scratch space allows %d simultaneous SRA conversion(s), not %d; reducing.", fit, conversions)
            resources.set_process_limit(fit)
    if not include_duplicates:
        store.db.execute("UPDATE records SET download_status='SKIPPED_DUPLICATE' WHERE in_scope=1 AND duplicate_group_id != '' "
                         "AND preferred = 0 AND (download_status IS NULL OR download_status IN ('', 'NOT_ATTEMPTED', 'SKIPPED_DUPLICATE'))")
        store.db.commit()
    for name, ad in by_name.items():
        where = f"adapter = ? AND {_TODO}{skip_dup}"
        todo_n = store.count(where, [name])
        if not todo_n:
            continue
        log.info("%s: %d record(s) to download", name, todo_n)
        dest = out / "raw_reads" if _is_reads(ad) else out / "genomes" / name
        ids = [row[0] for row in store.db.execute(f"SELECT id FROM records WHERE in_scope=1 AND {where} ORDER BY id", [name])]
        for i in range(0, len(ids), chunk):
            part = ids[i:i + chunk]
            batch = list(store.iter_records(f"id IN ({','.join('?' * len(part))})", part))
            if _is_reads(ad):
                ad.download_many(batch, dest)
            else:
                def work(r: StandardRecord) -> StandardRecord:
                    return ad.download(r, dest / (r.country or "Unknown_Country"))
                with ThreadPoolExecutor(max_workers=max(1, threads)) as pool:
                    list(pool.map(work, batch))
            for r in batch:
                store.update(r._id, **{k: getattr(r, k) for k in _PERSIST})
                log.info("%s %s -> %s", r.repository, r.accession, r.download_status)
    if not include_duplicates:
        retry_via_alternate_copies(store, by_name, out)
    return 0


def retry_via_alternate_copies(store: RecordStore, by_name: dict, out: Path) -> int:
    """A raw-read run whose preferred copy failed is tried again through the other repositories that list the same run
    (e.g. ENA FASTQ failed -> the NCBI_SRA / DDBJ copy via the SRA Toolkit). The failure is kept in the status text of the
    abandoned copy, so nothing is hidden; if every route fails the preferred copy stays FAILED. Returns the number recovered."""
    recovered = 0
    failed = list(store.db.execute(
        "SELECT id, duplicate_group_id, repository, download_status FROM records WHERE in_scope=1 AND data_type='raw_reads' "
        "AND preferred=1 AND duplicate_group_id != '' AND download_status LIKE 'FAILED%'"))
    for row in failed:
        sibs = list(store.db.execute(
            "SELECT id, adapter FROM records WHERE in_scope=1 AND duplicate_group_id=? AND preferred=0 AND id != ? "
            "AND (download_status IS NULL OR download_status IN ('', 'NOT_ATTEMPTED') OR download_status LIKE 'SKIPPED_DUPLICATE%') "
            "ORDER BY (file_url IS NULL OR file_url = ''), id", [row["duplicate_group_id"], row["id"]]))
        for sib in sibs:
            ad = by_name.get(sib["adapter"])
            if ad is None or not _is_reads(ad):
                continue
            rec = next(store.iter_records("id = ?", [sib["id"]]))
            ad.download_many([rec], out / "raw_reads")
            store.update(rec._id, **{k: getattr(rec, k) for k in _PERSIST})
            if rec.download_status == "DOWNLOADED":
                store.update(sib["id"], preferred=1)
                store.update(row["id"], preferred=0, download_status=(
                    f"SKIPPED_DUPLICATE: copy from {row['repository']} failed ({row['download_status'][8:120]}); recovered via {rec.repository}")[:300])
                log.warning("%s: primary copy failed, recovered via %s", rec.accession, rec.repository)
                recovered += 1
                break
            store.update(sib["id"], download_status="SKIPPED_DUPLICATE")
            log.warning("%s: alternate copy via %s also failed: %s", rec.accession, rec.repository, rec.download_status)
    return recovered


def fingerprint_downloaded(store: RecordStore) -> None:
    """Sequence fingerprints for downloaded genome/assembly FASTA files (reads use accession + file checksums only)."""
    from .fingerprint import fingerprint_fasta
    for r in list(store.iter_records("data_type IN ('genome','assembly') AND download_status='DOWNLOADED' "
                                     "AND file_path != '' AND (sequence_sha256 IS NULL OR sequence_sha256 = '')")):
        try:
            fp = fingerprint_fasta(Path(r.file_path))
        except (OSError, EOFError) as exc:
            log.warning("Could not fingerprint %s: %s", r.accession, exc)
            continue
        store.update(r._id, file_sha256=fp["file_sha256"], sequence_sha256=fp["sequence_sha256"],
                     sequence_sha256_normalized=fp["sequence_sha256_normalized"])


DUP = "duplicate_group_id != ''"
BIOS = "biosample_accession != ''"
PREF = "duplicate_group_id = '' OR preferred = 1"
READS_PREF = "data_type = 'raw_reads' AND (duplicate_group_id = '' OR preferred = 1)"


def summarize(store: RecordStore, errors, query, repos, status, mode=None, plan=None, usage=None) -> dict[str, Any]:
    g = store.group_counts
    total = store.count()
    sample_expr = "COALESCE(NULLIF(biosample_accession,''), NULLIF(sample_id,''), repository || ':' || accession)"
    out = _summary_dict(store, errors, query, repos, status, mode, plan, usage, g, total, sample_expr)
    comp = out["completeness"]
    rec, ex = out["reconciliation"], out["expanded_discovery"]
    extra = []
    if rec.get("enabled") and not rec.get("complete", True):
        extra.append("RECONCILIATION INCOMPLETE: " + rec.get("incomplete_reason", ""))
    if ex.get("enabled") and not ex.get("exhaustive", False):
        extra.append("EXPANDED DISCOVERY IS NOT EXHAUSTIVE: " + ex.get("statement", ""))
    if extra:
        comp["statement"] = (comp.get("statement", "") + " " + " ".join(extra)).strip()
    comp["reconciliation_complete"] = bool(rec.get("complete", True)) if rec.get("enabled") else None
    comp["expanded_discovery_exhaustive"] = bool(ex.get("exhaustive", False)) if ex.get("enabled") else None
    return out


def _summary_dict(store, errors, query, repos, status, mode, plan, usage, g, total, sample_expr) -> dict[str, Any]:
    return {
        "search_date": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "retrieval_mode": mode or {},
        "resources": {"allocation": plan.to_dict() if plan else None, "actual_usage": usage},
        "repositories_requested": repos,
        "repository_status": status or {},
        "repository_errors": errors,
        "total_records": total,
        "unique_accessions": store.scalar(f"SELECT COUNT(DISTINCT accession) FROM records {store._w()}"),
        "unique_samples": store.scalar(f"SELECT COUNT(DISTINCT {sample_expr}) FROM records {store._w()}"),
        "unique_after_dedup": store.scalar(
            f"SELECT COUNT(DISTINCT COALESCE(NULLIF(duplicate_group_id,''), repository || ':' || accession || ':' || data_type)) FROM records {store._w()}"),
        "duplicate_groups": store.scalar(f"SELECT COUNT(DISTINCT duplicate_group_id) FROM records {store._w(DUP)}"),
        "unique_biosamples": store.scalar(f"SELECT COUNT(DISTINCT biosample_accession) FROM records {store._w(BIOS)}"),
        "by_repository": g("repository"), "by_pathogen": g("pathogen"),
        "by_country": g("country"), "by_continent": g("continent"),
        "by_data_type": g("data_type"), "by_collection_year": g("CASE WHEN collection_date GLOB '[12][0-9][0-9][0-9]*' THEN substr(collection_date,1,4) ELSE '' END"),
        "by_download_status": g("download_status"),
        "estimated_download_bytes": store.scalar(f"SELECT COALESCE(SUM(file_size),0) FROM records {store._w(READS_PREF)}"),
        "estimated_total_bases": store.scalar(f"SELECT COALESCE(SUM(genome_length),0) FROM records {store._w(PREF)}"),
        "records_with_missing_country": store.count("country IS NULL OR country = ''"),
        "records_with_missing_collection_date": count_unusable_dates(store),
        "user_exclusions": dict(getattr(store, "excluded_accessions", {}) or {}),
        "query": effective_query(query),
        "filters": filter_report(query, status or {}),
        **repository_report(store, status or {}, query, repos, mode or {}),
        "reconciliation": reconciliation_report(store, getattr(store, "reconciliation_summary", None), status or {}),
        "resume_verification": getattr(store, "resume_verification", None),
        "expanded_discovery": expansion_report(store, getattr(store, "expansion_summary", None)),
    }


def write_outputs(out: Path, store: RecordStore, dup_log, summary, stamp: str) -> None:
    """Streams from the store: memory use does not grow with the number of records."""
    meta, rep = out / "metadata", out / "reports"
    meta.mkdir(parents=True, exist_ok=True); rep.mkdir(parents=True, exist_ok=True)
    cols = StandardRecord.column_names()
    with open(meta / "standardized_metadata.tsv", "w", newline="", encoding="utf-8") as ft, \
         open(meta / "standardized_metadata.csv", "w", newline="", encoding="utf-8") as fc, \
         open(meta / "original_metadata.jsonl", "w", encoding="utf-8") as fj:
        wt = csv.DictWriter(ft, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        wc = csv.DictWriter(fc, fieldnames=cols, delimiter=",", extrasaction="ignore")
        wt.writeheader(); wc.writeheader()
        for r in store.iter_records():
            row = r.to_row()
            wt.writerow(row); wc.writerow(row)
            fj.write(json.dumps({"repository": r.repository, "accession": r.accession, "original": r.raw_metadata}, ensure_ascii=False) + "\n")
    if dup_log:                                   # an empty list means the store already streamed the file
        with open(rep / "deduplication_decisions.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=["duplicate_group_id", "repository", "accession", "basis", "group_size", "decision"], delimiter="\t")
            w.writeheader(); w.writerows(dup_log)
    with open(rep / "reconciliation.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["source_repository", "source_accession", "target_repository", "status", "target_accessions", "detail", "checked_at"])
        w.writerows(store.db.execute("SELECT source_repository, source_accession, target_repository, status, target_accessions, "
                                     "detail, checked_at FROM reconciliation WHERE current=1 ORDER BY source_repository, source_accession, target_repository"))
    (rep / "retrieval_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False))
    (rep / f"retrieval_summary_{stamp}.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False))
    with open(rep / "failed_downloads.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t"); w.writerow(["repository", "accession", "status"])
        for r in store.iter_records("download_status LIKE 'FAILED%'"):
            w.writerow([r.repository, r.accession, r.download_status])


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO)
    for handler in logging.getLogger().handlers:
        handler.setFormatter(RedactingFormatter("%(asctime)s [%(levelname)s] %(message)s"))
    logging.getLogger("country_converter").setLevel(logging.ERROR)
    try:
        cfg = load_config(args)
        return run(cfg, args.metadata_only, args.dry_run, args.yes, args.include_duplicates)
    except (ValueError, FileNotFoundError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

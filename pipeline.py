#!/usr/bin/env python3
"""Configurable discovery and download CLI for public sequencing datasets."""

from __future__ import annotations

import argparse
import calendar
import json
import logging
import os
import re
import resource
import shutil
import sys
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd
import yaml

if __package__:
    from .modules.database import RunDatabase
    from .modules.discovery import SequenceRepositoryClient
    from .modules.fastq_download import (
        DIRECTORY_PRESETS,
        FastqDownloadManager,
        _fastq_sources,
        resolve_directory_template,
        validate_downloaded_runs,
        write_download_results,
    )
    from .modules import output_paths, resources as resource_manager
    from .modules.http_retry import RetryPolicy
    from .modules.logger_setup import setup_logging
    from .modules.record_filters import (
        _date_matches,  # noqa: F401  (re-exported: tests and callers use pipeline.<name>)
        _filter_records,  # noqa: F401
        _matches_platform,  # noqa: F401
        _normalize_date,
        _numeric,  # noqa: F401
        _record_date,  # noqa: F401
        _size_bytes,  # noqa: F401
        filter_records,
    )
else:
    from modules.database import RunDatabase
    from modules.discovery import SequenceRepositoryClient
    from modules.fastq_download import (
        DIRECTORY_PRESETS,
        FastqDownloadManager,
        _fastq_sources,
        resolve_directory_template,
        validate_downloaded_runs,
        write_download_results,
    )
    from modules import output_paths, resources as resource_manager
    from modules.http_retry import RetryPolicy
    from modules.logger_setup import setup_logging
    from modules.record_filters import (
        _date_matches,  # noqa: F401  (re-exported: tests and callers use pipeline.<name>)
        _filter_records,  # noqa: F401
        _matches_platform,  # noqa: F401
        _normalize_date,
        _numeric,  # noqa: F401
        _record_date,  # noqa: F401
        _size_bytes,  # noqa: F401
        filter_records,
    )


def _load_config(path: str | Path) -> dict[str, Any]:
    config_path = Path(path)
    if not config_path.exists():
        raise FileNotFoundError(f"Configuration file not found: {config_path}")
    with config_path.open(encoding="utf-8") as handle:
        config = yaml.safe_load(handle) or {}
    if not isinstance(config, dict):
        raise ValueError(f"Configuration root must be a mapping: {config_path}")

    config.setdefault("ncbi", {})
    config.setdefault("organism", {})
    config.setdefault("search", {})
    config.setdefault("geography", {})
    config.setdefault("filters", {})
    config.setdefault("date_filter", {})
    config.setdefault("download", {})
    config.setdefault("output", {})
    config["ncbi"]["email"] = os.environ.get(
        "NCBI_EMAIL", config["ncbi"].get("email", "")
    )
    config["ncbi"]["api_key"] = os.environ.get(
        "NCBI_API_KEY", config["ncbi"].get("api_key", "")
    )
    evidence_file = config["geography"].get("publication_evidence_file")
    if evidence_file:
        evidence_path = Path(evidence_file).expanduser()
        if not evidence_path.is_absolute():
            evidence_path = config_path.resolve().parent / evidence_path
        config["geography"]["publication_evidence_file"] = str(
            evidence_path.resolve()
        )
    return config


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Discover, preview, validate, and download public WGS FASTQ datasets."
    )
    parser.add_argument(
        "command",
        nargs="?",
        choices=(
            "search",
            "preview",
            "download",
            "resume",
            "metadata",
            "qc",
            "report",
            "validate",
            "status",
            "update",
            "config",
        ),
        default="search",
    )
    parser.add_argument("--config", default="config.yaml")
    parser.add_argument("--search-id")
    parser.add_argument(
        "--latest",
        action="store_true",
        help="Target the most recent saved search in SQLite.",
    )
    parser.add_argument("--output-dir")
    parser.add_argument("--log-dir")
    parser.add_argument(
        "--organize-by",
        "--directory-template",
        dest="directory_template",
        help=(
            "Directory structure preset ("
            + ", ".join(sorted(DIRECTORY_PRESETS))
            + ") or custom template such as '{organism}/{country}/FASTQ'."
        ),
    )
    parser.add_argument("--organism", action="append", dest="organisms")
    parser.add_argument("--taxid", action="append", type=int, dest="taxids")
    parser.add_argument(
        "--taxonomic-group", action="append", dest="taxonomic_groups"
    )
    parser.add_argument("--all-organisms", action="store_true")
    parser.add_argument("--continent")
    parser.add_argument("--country", action="append", dest="countries")
    parser.add_argument(
        "--region", action="append", dest="regions",
        help="UN sub-region, e.g. 'Eastern Africa' or 'South-eastern Asia' (repeatable).",
    )
    parser.add_argument(
        "--global", action="store_true", dest="global_scope",
        help="Explicitly search worldwide, ignoring any geography in the config file.",
    )
    parser.add_argument(
        "--source",
        "--sources",
        action="append",
        dest="sources",
        help="Repository sources to query (ENA, NCBI). Repeat or comma-separate.",
    )
    parser.add_argument(
        "--ncbi-route",
        choices=("auto", "sra", "biosample_first"),
        help="NCBI discovery strategy (auto, sra, or biosample_first).",
    )
    parser.add_argument("--ena-rate", type=float, help="ENA requests per second.")
    parser.add_argument("--ncbi-rate", type=float, help="NCBI requests per second.")
    parser.add_argument("--cache-ttl-hours", type=float)
    parser.add_argument("--platform", action="append", dest="platforms")
    parser.add_argument(
        "--sequencing-technology", action="append", dest="sequencing_technologies"
    )
    parser.add_argument(
        "--instrument-platform", action="append", dest="instrument_platforms"
    )
    parser.add_argument("--instrument-model", action="append", dest="instrument_models")
    parser.add_argument("--strategy")
    parser.add_argument("--library-source")
    parser.add_argument("--library-selection")
    parser.add_argument("--layout", choices=("ANY", "PAIRED", "SINGLE"))
    parser.add_argument("--exclude-missing-fastq", action="store_true", default=None)
    parser.add_argument("--min-read-count", "--min-reads", dest="min_read_count", type=int)
    parser.add_argument("--max-read-count", "--max-reads", dest="max_read_count", type=int)
    parser.add_argument("--exclude-zero-reads", action="store_true", default=None)
    parser.add_argument("--min-read-length", type=int)
    parser.add_argument("--max-read-length", type=int)
    parser.add_argument("--min-file-size", type=int)
    parser.add_argument("--max-file-size", type=int)
    parser.add_argument(
        "--date-field",
        choices=("collection", "submission", "release", "update"),
        help="Date field used with --start-date, --end-date, or --last.",
    )
    parser.add_argument("--start-date")
    parser.add_argument("--end-date")
    parser.add_argument("--last", help="Relative interval such as 30d, 6m, or 2y.")
    parser.add_argument(
        "--missing-date",
        choices=("include", "exclude"),
        default=None,
        help="Whether to retain runs missing the selected date field.",
    )
    parser.add_argument("--max-results", type=int)
    parser.add_argument("--threads", type=int)
    parser.add_argument("--max-retries", type=int)
    parser.add_argument("--conversion-threads", type=int)
    resource_manager.add_arguments(parser)
    parser.add_argument("--connect-timeout", type=float)
    parser.add_argument("--read-timeout", type=float)
    parser.add_argument("--backoff-initial", type=float)
    parser.add_argument("--backoff-max", type=float)
    parser.add_argument("--temp-dir", help="Temporary directory for SRA conversion.")
    parser.add_argument("--sra-cache-dir", help="Cache directory for prefetched SRA archives.")
    parser.add_argument(
        "--ncbi-fallback",
        dest="ncbi_fallback",
        action="store_true",
        default=None,
        help="Enable NCBI SRA Toolkit conversion fallback.",
    )
    parser.add_argument(
        "--no-ncbi-fallback",
        dest="ncbi_fallback",
        action="store_false",
        help="Disable NCBI SRA Toolkit conversion fallback.",
    )
    parser.add_argument(
        "--skip-existing",
        dest="skip_existing",
        action="store_true",
        default=None,
        help="Skip downloading runs whose validated local FASTQ files already exist (default).",
    )
    parser.add_argument(
        "--no-skip-existing",
        dest="skip_existing",
        action="store_false",
        help="Re-download files even if existing valid files are present.",
    )
    parser.add_argument(
        "--exhaustive",
        action="store_true",
        help=(
            "Retrieve all matching records; streams ENA results and follows "
            "NCBI history pages, overriding configured max_results."
        ),
    )
    parser.add_argument(
        "--batch-size",
        type=int,
        default=None,
        help="Maximum number of runs submitted to the downloader at once (default from config or 50).",
    )
    parser.add_argument("--select-run", action="append", dest="selected_runs")
    parser.add_argument(
        "--select-runs-file",
        help="Path to a text, CSV, or TSV file listing run accessions to download.",
    )
    parser.add_argument(
        "--interactive-select",
        action="store_true",
        help="Interactively select datasets from the preview before downloading.",
    )
    parser.add_argument(
        "--retry-failed",
        action="store_true",
        default=None,
        help="Restrict download/resume to failed, interrupted, unavailable, or unattempted runs.",
    )
    parser.add_argument(
        "--force-redownload",
        action="store_true",
        default=None,
        help="Re-download files even if valid local FASTQ files already exist.",
    )
    parser.add_argument(
        "--plan-only",
        "--dry-run",
        dest="plan_only",
        action="store_true",
        help="Prepare and save the download plan and manifest without transferring files.",
    )
    parser.add_argument(
        "--download",
        action="store_true",
        help="Download after displaying the matching-run preview and confirmation.",
    )
    parser.add_argument("--yes", action="store_true", help="Skip interactive download confirmation.")
    parser.add_argument("--metadata-only", action="store_true", help="Search and export metadata only.")
    parser.add_argument(
        "--refresh",
        "--force-restart",
        dest="refresh",
        action="store_true",
        help="Ignore cached search results and query repositories again.",
    )
    parser.add_argument("--verbose", action="store_true")
    return parser


def _apply_download_overrides(config: dict[str, Any], args: argparse.Namespace) -> int:
    download = config.setdefault("download", {})
    output = config.setdefault("output", {})
    output_paths.apply(config, getattr(args, "output_dir", None))
    if getattr(args, "log_dir", None):
        output["log_dir"] = args.log_dir
    if getattr(args, "directory_template", None):
        resolve_directory_template(args.directory_template)
        output["directory_structure"] = args.directory_template
    if getattr(args, "threads", None) is not None:
        if args.threads < 1:
            raise ValueError("--threads must be positive")
        download["threads"] = args.threads
    batch_size = getattr(args, "batch_size", None)
    if batch_size is None:
        batch_size = int(download.get("batch_size", 50))
    if int(batch_size) < 1:
        raise ValueError("--batch-size must be positive")
    download["batch_size"] = int(batch_size)
    if getattr(args, "max_retries", None) is not None:
        if args.max_retries < 1:
            raise ValueError("--max-retries must be positive")
        download["max_retries"] = args.max_retries
    if getattr(args, "conversion_threads", None) is not None:
        if args.conversion_threads < 1:
            raise ValueError("--conversion-threads must be positive")
        download["conversion_threads"] = args.conversion_threads
    if getattr(args, "connect_timeout", None) is not None:
        if args.connect_timeout <= 0:
            raise ValueError("--connect-timeout must be positive")
        download["connect_timeout_seconds"] = args.connect_timeout
    if getattr(args, "read_timeout", None) is not None:
        if args.read_timeout <= 0:
            raise ValueError("--read-timeout must be positive")
        download["read_timeout_seconds"] = args.read_timeout
    if getattr(args, "backoff_initial", None) is not None:
        if args.backoff_initial < 0:
            raise ValueError("--backoff-initial cannot be negative")
        download["backoff_initial_seconds"] = args.backoff_initial
    if getattr(args, "backoff_max", None) is not None:
        if args.backoff_max < float(download.get("backoff_initial_seconds", 1)):
            raise ValueError("--backoff-max cannot be less than backoff_initial_seconds")
        download["backoff_max_seconds"] = args.backoff_max
    if getattr(args, "temp_dir", None):
        download["temp_dir"] = args.temp_dir
    if getattr(args, "sra_cache_dir", None):
        download["sra_cache_dir"] = args.sra_cache_dir
    if getattr(args, "ncbi_fallback", None) is not None:
        download["ncbi_fallback"] = bool(args.ncbi_fallback)
    if getattr(args, "skip_existing", None) is not None:
        download["skip_existing"] = bool(args.skip_existing)
    if getattr(args, "force_redownload", None):
        download["force_redownload"] = True
    if getattr(args, "retry_failed", None):
        download["retry_failed"] = True
    if getattr(args, "selected_runs", None):
        download["selected_runs"] = list(args.selected_runs)
    if getattr(args, "select_runs_file", None):
        download["select_runs_file"] = args.select_runs_file
    _resolve_resources(config, args)
    return int(download["batch_size"])


def _resolve_resources(config: dict[str, Any], args: argparse.Namespace) -> None:
    """Fill download.threads / conversion_threads / max_processes from the detected machine unless the user set them."""
    if config.get("_resources_resolved"):
        return
    resource_manager.apply_aliases(args)
    plan = resource_manager.resolve(config, args, out_dir=config.get("output", {}).get("base_dir") or ".")
    config["_resources_resolved"] = True
    log = logging.getLogger("WGSDataPipeline")
    for line in resource_manager.summary_lines(plan):
        (log.warning if line.lstrip().startswith("WARNING") else log.info)(line)


def _apply_cli_overrides(config: dict[str, Any], args: argparse.Namespace) -> None:
    organism = config.setdefault("organism", {})
    search = config.setdefault("search", {})
    geography = config.setdefault("geography", {})
    filters = config.setdefault("filters", {})
    _apply_download_overrides(config, args)

    has_specific_taxa = bool(
        getattr(args, "organisms", None)
        or getattr(args, "taxids", None)
        or getattr(args, "taxonomic_groups", None)
    )
    if args.all_organisms and has_specific_taxa:
        raise ValueError(
            "--all-organisms cannot be combined with --organism, --taxid, or --taxonomic-group"
        )
    if getattr(args, "organisms", None):
        organism["names"] = args.organisms
        organism["all_organisms"] = False
    if getattr(args, "taxids", None):
        organism["taxids"] = args.taxids
        organism["all_organisms"] = False
    if getattr(args, "taxonomic_groups", None):
        organism["selected_groups"] = args.taxonomic_groups
        organism["all_organisms"] = False
    if args.all_organisms:
        organism["all_organisms"] = True
    if args.continent is not None:
        geography["continent"] = args.continent
    if args.countries:
        geography["countries"] = args.countries
    if getattr(args, "regions", None):
        geography["regions"] = args.regions
    if getattr(args, "global_scope", False):
        geography.clear()
        geography["scope"] = "global"
    if getattr(args, "sources", None):
        parsed_sources: list[str] = []
        for entry in args.sources:
            for item in str(entry).split(","):
                cleaned = item.strip().upper()
                if cleaned and cleaned not in parsed_sources:
                    parsed_sources.append(cleaned)
        if not parsed_sources:
            raise ValueError("--sources must specify ENA and/or NCBI")
        search["sources"] = parsed_sources
    if getattr(args, "ncbi_route", None):
        search["ncbi_discovery_route"] = args.ncbi_route
    if getattr(args, "ena_rate", None) is not None:
        if args.ena_rate <= 0:
            raise ValueError("--ena-rate must be positive")
        search["ena_requests_per_second"] = args.ena_rate
    if getattr(args, "ncbi_rate", None) is not None:
        if args.ncbi_rate <= 0:
            raise ValueError("--ncbi-rate must be positive")
        search["ncbi_requests_per_second"] = args.ncbi_rate
    if getattr(args, "cache_ttl_hours", None) is not None:
        if args.cache_ttl_hours < 0:
            raise ValueError("--cache-ttl-hours cannot be negative")
        search["cache_ttl_hours"] = args.cache_ttl_hours
    if args.platforms:
        search["platforms"] = args.platforms
    if args.sequencing_technologies:
        search["sequencing_technologies"] = args.sequencing_technologies
    if args.instrument_platforms:
        search["instrument_platforms"] = args.instrument_platforms
    if args.instrument_models:
        search["instrument_models"] = args.instrument_models
    if args.strategy is not None:
        search["library_strategy"] = (
            "" if args.strategy.strip().upper() in {"ANY", "ALL"} else args.strategy
        )
    if args.library_source is not None:
        search["library_source"] = args.library_source
    if args.library_selection is not None:
        search["library_selection"] = args.library_selection
    if args.layout is not None:
        search["library_layout"] = args.layout
    if getattr(args, "exclude_missing_fastq", None) is not None:
        search["exclude_missing_fastq"] = bool(args.exclude_missing_fastq)
    if getattr(args, "min_read_count", None) is not None:
        filters["min_read_count"] = args.min_read_count
    if getattr(args, "max_read_count", None) is not None:
        filters["max_read_count"] = args.max_read_count
    if getattr(args, "exclude_zero_reads", None) is not None:
        filters["exclude_zero_reads"] = bool(args.exclude_zero_reads)
    if getattr(args, "min_read_length", None) is not None:
        filters["min_read_length"] = args.min_read_length
    if getattr(args, "max_read_length", None) is not None:
        filters["max_read_length"] = args.max_read_length
    if getattr(args, "min_file_size", None) is not None:
        filters["min_file_size"] = args.min_file_size
    if getattr(args, "max_file_size", None) is not None:
        filters["max_file_size"] = args.max_file_size
    if args.max_results is not None:
        if args.max_results < 1:
            raise ValueError("--max-results must be positive")
        search["max_results"] = args.max_results
        search["discovery_mode"] = "bounded"
    if args.exhaustive:
        if args.max_results is not None:
            raise ValueError("--exhaustive cannot be combined with --max-results")
        search["discovery_mode"] = "exhaustive"
        search["max_results"] = None
    date_field = getattr(args, "date_field", None)
    if (args.start_date or args.end_date or args.last) and not date_field:
        raise ValueError("--start-date, --end-date, and --last require --date-field")
    if date_field:
        config.setdefault("date_filter", {})["field"] = date_field
        prefix = f"{date_field}_date"
        if args.start_date:
            if _normalize_date(args.start_date) is None:
                raise ValueError(f"Invalid --start-date: {args.start_date}")
            filters[f"{prefix}_from"] = args.start_date
        if args.end_date:
            if _normalize_date(args.end_date) is None:
                raise ValueError(f"Invalid --end-date: {args.end_date}")
            filters[f"{prefix}_to"] = args.end_date
        if args.last:
            filters[f"{prefix}_from"] = _relative_date_start(args.last)
            filters[f"{prefix}_to"] = datetime.now(timezone.utc).date().isoformat()
    if getattr(args, "missing_date", None):
        config.setdefault("date_filter", {})["missing"] = args.missing_date


def _relative_date_start(interval: str) -> str:
    match = re.fullmatch(r"(\d+)([dmy])", interval.strip().lower())
    if not match:
        raise ValueError("--last must use a positive interval such as 30d, 6m, or 2y")
    amount, unit = int(match.group(1)), match.group(2)
    if amount < 1:
        raise ValueError("--last interval must be positive")
    today = datetime.now(timezone.utc).date()
    if unit == "d":
        from datetime import timedelta

        return (today - timedelta(days=amount)).isoformat()
    months = amount if unit == "m" else amount * 12
    month_index = today.year * 12 + today.month - 1 - months
    year, month = divmod(month_index, 12)
    month += 1
    day = min(today.day, calendar.monthrange(year, month)[1])
    return datetime(year, month, day).date().isoformat()


def _estimated_download_bytes(records: list[dict[str, Any]]) -> tuple[int, int]:
    estimated = 0
    unknown = 0
    for record in records:
        raw_size = str(record.get("fastq_bytes", "")).strip()
        if not raw_size:
            raw_size = str(record.get("size_bytes", "")).strip()
        parts = [part.strip().replace(",", "") for part in raw_size.split(";")]
        if parts and all(part.isdigit() for part in parts):
            estimated += sum(int(part) for part in parts if part)
            continue
        file_sizes = [
            str(file.get("size", file.get("filesize", ""))).strip()
            for file in record.get("ncbi_fastq_files", [])
            if isinstance(file, dict)
        ]
        if file_sizes and all(value.isdigit() for value in file_sizes):
            estimated += sum(int(value) for value in file_sizes)
            continue
        unknown += 1
    return estimated, unknown


def _ensure_download_manifest(
    records: list[dict[str, Any]], output_dir: Path, search_id: str
) -> Path:
    manifest_path = output_dir / "metadata" / f"download_manifest_{search_id}.csv"
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    if not manifest_path.exists():
        pd.DataFrame(records).to_csv(manifest_path, index=False)
    return manifest_path


def _download_in_batches(
    manager: FastqDownloadManager,
    records: list[dict[str, Any]],
    batch_size: int,
    output_dir: Path,
    logger: logging.Logger,
) -> list[dict[str, Any]]:
    if batch_size < 1:
        raise ValueError("--batch-size must be positive")
    results: list[dict[str, Any]] = []
    for offset in range(0, len(records), batch_size):
        batch = records[offset : offset + batch_size]
        usage = resource.getrusage(resource.RUSAGE_SELF)
        logger.info(
            "Downloading batch %d (%d runs); free disk=%d bytes, "
            "process CPU=%.1fs, peak RSS=%.1f MiB.",
            offset // batch_size + 1,
            len(batch),
            shutil.disk_usage(output_dir).free,
            usage.ru_utime + usage.ru_stime,
            usage.ru_maxrss / 1024,
        )
        results.extend(manager.download_all(batch))
    return results


def _write_metadata(records: list[dict[str, Any]], output_dir: Path) -> None:
    metadata_dir = output_dir / "metadata"
    metadata_dir.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame(records)
    if frame.empty:
        frame = pd.DataFrame(
            columns=[
                "run_accession",
                "experiment_accession",
                "biosample_accession",
                "bioproject_accession",
                "taxid",
                "organism",
                "strain",
                "isolate",
                "host",
                "isolation_source",
                "collection_country",
                "collection_location_raw",
                "collection_location_source",
                "collection_date",
                "continent",
                "sequencing_platform",
                "instrument_platform",
                "instrument_model",
                "sequencing_technology",
                "library_strategy",
                "library_source",
                "library_selection",
                "library_layout",
                "avg_read_length",
                "read_count",
                "base_count",
                "country",
                "fastq_ftp",
                "fastq_bytes",
                "fastq_md5",
                "publication_information",
                "pubmed_id",
                "publication_doi",
                "raw_ena_metadata",
                "raw_ena_sample_metadata",
                "raw_ena_study_metadata",
                "raw_ncbi_runinfo",
                "raw_ncbi_sra_metadata",
                "download_status",
            ]
        )
    frame.to_csv(metadata_dir / "all_runs_metadata.csv", index=False)
    frame.to_csv(metadata_dir / "all_runs_metadata.tsv", sep="\t", index=False)
    frame.to_json(metadata_dir / "all_runs_metadata.json", orient="records", indent=2)
    try:
        frame.to_excel(metadata_dir / "all_runs_metadata.xlsx", index=False)
    except ImportError:
        logging.getLogger("WGSDataPipeline").warning(
            "Excel export skipped: install openpyxl to enable XLSX output"
        )

    if "continent" in frame.columns and "country" in frame.columns:
        for (continent, country), subset in frame.groupby(
            ["continent", "country"], dropna=False
        ):
            safe_continent = re.sub(r"[^\w.-]+", "_", str(continent or "Unknown_Continent"))
            safe_country = re.sub(r"[^\w.-]+", "_", str(country or "Unknown_Country"))
            directory = metadata_dir / "by_country" / safe_continent / safe_country
            directory.mkdir(parents=True, exist_ok=True)
            subset.to_csv(directory / "metadata.csv", index=False)
            subset.to_csv(directory / "metadata.tsv", sep="\t", index=False)
            subset.to_json(directory / "metadata.json", orient="records", indent=2)


def _write_reports(
    records: list[dict[str, Any]],
    output_dir: Path,
    discovered_count: int,
    excluded_count: int = 0,
    potential_duplicates: list[dict[str, Any]] | None = None,
    discovery_stats: dict[str, Any] | None = None,
) -> None:
    reports = output_dir / "reports"
    reports.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame(records)
    estimated_download_bytes, unknown_download_size_runs = (
        _estimated_download_bytes(records)
    )
    if frame.empty:
        stats = {
            "total_datasets_discovered": discovered_count,
            "total_unique_runs": 0,
            "total_matching_runs": 0,
            "total_excluded_datasets": excluded_count,
            "paired_end_datasets": 0,
            "single_end_datasets": 0,
            "fastq_available": 0,
            "downloaded_successfully": 0,
            "download_failed": 0,
            "fastq_unavailable": 0,
            "duplicate_run_accessions": 0,
            "platform_metadata_missing": 0,
            "datasets_by_country": {},
            "datasets_by_organism": {},
            "datasets_by_platform": {},
            "estimated_download_bytes": estimated_download_bytes,
            "runs_with_unknown_download_size": unknown_download_size_runs,
        }
    else:
        layout = frame.get("library_layout", pd.Series(dtype=str)).astype(str).str.upper()
        if "fastq_available" in frame:
            fastq_available_count = int(
                frame["fastq_available"].fillna(False).astype(bool).sum()
            )
        else:
            links = (
                frame.get("fastq_ftp", pd.Series(index=frame.index, dtype=str))
                .fillna("")
                .astype(str)
                .str.strip()
                .str.lower()
            )
            fastq_available_count = int((~links.isin({"", "nan", "none", "na", "n/a"})).sum())
        stats = {
            "total_datasets_discovered": discovered_count,
            "total_unique_runs": frame["run_accession"].nunique(),
            "total_matching_runs": len(frame),
            "total_excluded_datasets": excluded_count,
            "paired_end_datasets": int(layout.str.contains("PAIR").sum()),
            "single_end_datasets": int(layout.str.contains("SINGLE").sum()),
            "fastq_available": fastq_available_count,
            "downloaded_successfully": int(
                frame.get("download_status", pd.Series(index=frame.index, dtype=str))
                .eq("downloaded")
                .sum()
            ),
            "download_failed": int(
                frame.get("download_status", pd.Series(index=frame.index, dtype=str))
                .eq("failed")
                .sum()
            ),
            "download_unavailable": int(
                frame.get("download_status", pd.Series(index=frame.index, dtype=str))
                .eq("unavailable")
                .sum()
            ),
            "download_in_progress": int(
                frame.get("download_status", pd.Series(index=frame.index, dtype=str))
                .eq("downloading")
                .sum()
            ),
            "download_not_attempted": int(
                frame.get("download_status", pd.Series(index=frame.index, dtype=str))
                .fillna("not_attempted")
                .isin({"", "not_attempted"})
                .sum()
            ),
            "fastq_unavailable": len(frame) - fastq_available_count,
            "duplicate_run_accessions": int(
                frame.get("source_database", pd.Series(index=frame.index, dtype=str))
                .eq("BOTH")
                .sum()
            ),
            "platform_metadata_missing": int(
                frame.get(
                    "platform_metadata_status",
                    pd.Series(index=frame.index, dtype=str),
                )
                .eq("MISSING")
                .sum()
            ),
            "datasets_by_country": frame.groupby("country").size().to_dict(),
            "datasets_by_organism": frame.groupby("organism").size().to_dict()
            if "organism" in frame
            else {},
            "datasets_by_platform": frame.groupby("sequencing_platform").size().to_dict()
            if "sequencing_platform" in frame
            else {},
            "estimated_download_bytes": estimated_download_bytes,
            "runs_with_unknown_download_size": unknown_download_size_runs,
        }
    if discovery_stats:
        stats["discovery_mode"] = discovery_stats.get("discovery_mode")
        stats["discovery_complete"] = discovery_stats.get("discovery_complete")
        stats["provider_reported_totals"] = discovery_stats.get(
            "provider_reported_totals", {}
        )
        stats["provider_records_retrieved"] = discovery_stats.get(
            "provider_records_retrieved", {}
        )
        stats["provider_total_discrepancies"] = discovery_stats.get(
            "provider_total_discrepancies", {}
        )
        stats["provider_exhaustion_confirmed"] = discovery_stats.get(
            "provider_exhaustion_confirmed", {}
        )
    (reports / "qc_summary.json").write_text(json.dumps(stats, indent=2), encoding="utf-8")
    pd.DataFrame([{"metric": key, "value": json.dumps(value, default=str)} for key, value in stats.items()]).to_csv(
        reports / "qc_summary.csv", index=False
    )
    if "country" in frame:
        frame.groupby("country", dropna=False).size().rename("run_count").reset_index().to_csv(
            reports / "country_summary.csv", index=False
        )
    if "organism" in frame:
        frame.groupby("organism", dropna=False).size().rename("run_count").reset_index().to_csv(
            reports / "organism_summary.csv", index=False
        )
    if "platform_family" in frame:
        frame.groupby("platform_family", dropna=False).size().rename("run_count").reset_index().to_csv(
            reports / "platform_summary.csv", index=False
        )
    if "source_database" in frame:
        frame.groupby("source_database", dropna=False).size().rename("run_count").reset_index().to_csv(
            reports / "source_database_summary.csv", index=False
        )
        duplicates = frame[frame["source_database"] == "BOTH"]
    else:
        duplicates = pd.DataFrame()
    duplicates.to_csv(reports / "duplicate_detection_report.csv", index=False)
    potential = pd.DataFrame(potential_duplicates or [])
    if not potential.empty and records:
        accessions = {str(row.get("run_accession", "")) for row in records}
        potential = potential[
            potential["accession_a"].isin(accessions)
            & potential["accession_b"].isin(accessions)
        ]
    potential.to_csv(reports / "potential_biosample_duplicates.csv", index=False)
    if "platform_metadata_status" in frame:
        (
            frame.groupby("platform_metadata_status", dropna=False)
            .size()
            .rename("run_count")
            .reset_index()
            .to_csv(reports / "platform_metadata_status.csv", index=False)
        )

    fields = [
        "run_accession",
        "biosample_accession",
        "bioproject_accession",
        "organism",
        "country",
        "collection_date",
        "sequencing_platform",
        "instrument_model",
        "library_layout",
        "fastq_ftp",
    ]
    completeness = []
    for field in fields:
        if field in frame:
            values = frame[field].fillna("").astype(str).str.strip()
            present = int((~values.str.lower().isin({"", "nan", "none", "na", "n/a"})).sum())
        else:
            present = 0
        completeness.append(
            {
                "field": field,
                "present": present,
                "missing": len(frame) - present,
                "completeness_percent": round(100 * present / len(frame), 1) if len(frame) else 0,
            }
        )
    pd.DataFrame(completeness).to_csv(
        reports / "metadata_completeness.csv", index=False
    )


def _reproducibility_record(
    config: dict[str, Any], output_dir: Path, search_id: str = ""
) -> None:
    record = {
        "search_parameters": {
            "organism": config.get("organism", {}),
            "geography": config.get("geography", {}),
            "search": config.get("search", {}),
            "filters": config.get("filters", {}),
        },
        "sources": config.get("search", {}).get("sources", []),
        "search_date": datetime.now(timezone.utc).isoformat(),
        "search_id": search_id,
        "software_version": "1.0.0",
        "download_settings": config.get("download", {}),
    }
    path = output_dir / "reports" / "reproducibility.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record, indent=2, default=str), encoding="utf-8")


def _create_sra_converter(config: dict[str, Any], output_dir: Path):
    if __package__:
        from .modules.sra_conversion import SraFastqConverter
    else:
        from modules.sra_conversion import SraFastqConverter
    settings = config.get("download", {})
    return SraFastqConverter(
        output_dir=output_dir,
        threads=int(
            settings.get("conversion_threads", settings.get("threads", 4))
        ),
        temp_dir=settings.get("temp_dir"),
        sra_cache_dir=settings.get("sra_cache_dir"),
        prefetch_command=str(settings.get("prefetch_command", "prefetch")),
        fasterq_command=str(settings.get("fasterq_command", "fasterq-dump")),
        pigz_command=str(settings.get("pigz_command", "pigz")),
        gzip_command=str(settings.get("gzip_command", "gzip")),
        retries=int(settings.get("max_retries", 2)),
        directory_template=config.get("output", {}).get("directory_structure"),
    )


def _load_selected_runs(
    args: argparse.Namespace, config: dict[str, Any] | None = None
) -> set[str]:
    download_cfg = (config or {}).get("download", {})
    raw_items = getattr(args, "selected_runs", None) or download_cfg.get("selected_runs") or []
    selected: set[str] = set()
    for item in raw_items:
        for token in re.split(r"[\s,;]+", str(item).strip()):
            if token:
                selected.add(token)
    runs_file = getattr(args, "select_runs_file", None) or download_cfg.get("select_runs_file")
    if runs_file:
        path = Path(runs_file)
        if not path.is_file():
            raise FileNotFoundError(f"Run selection file not found: {path}")
        if path.suffix.lower() in {".csv", ".tsv"}:
            sep = "\t" if path.suffix.lower() == ".tsv" else ","
            df = pd.read_csv(path, sep=sep, dtype=str)
            col = next(
                (c for c in ("run_accession", "Run", "accession") if c in df.columns),
                None,
            )
            if col is None:
                raise ValueError(
                    f"Selection file {path} must contain a 'run_accession' or 'Run' column"
                )
            selected.update(
                val.strip()
                for val in df[col].dropna().astype(str)
                if val.strip()
            )
        else:
            for line in path.read_text(encoding="utf-8").splitlines():
                line = line.split("#", 1)[0].strip()
                if not line:
                    continue
                for token in re.split(r"[\s,;]+", line):
                    if token.strip():
                        selected.add(token.strip())
    return selected


def _interactive_select_runs(records: list[dict[str, Any]]) -> list[dict[str, Any]]:
    if not records:
        return []
    if not sys.stdin.isatty():
        raise ValueError("--interactive-select requires an interactive terminal")
    print("\nAvailable datasets for selection:")
    for idx, row in enumerate(records, start=1):
        print(
            f"  [{idx:>3}] {row.get('run_accession', '')} | "
            f"{row.get('organism', '')} | {row.get('country', '')} | "
            f"{row.get('sequencing_platform', '')} | {row.get('library_layout', '')} | "
            f"status={row.get('download_status', 'not_attempted')}"
        )
    raw = input(
        "\nSelect datasets ('all', indices/ranges like '1-3,5', or run accessions): "
    ).strip()
    if not raw or raw.lower() == "all":
        return records
    chosen: list[dict[str, Any]] = []
    seen: set[str] = set()
    by_acc = {str(row.get("run_accession", "")): row for row in records}
    for token in (part.strip() for part in raw.split(",") if part.strip()):
        range_match = re.fullmatch(r"(\d+)-(\d+)", token)
        if range_match:
            start, end = int(range_match.group(1)), int(range_match.group(2))
            if start < 1 or end > len(records) or start > end:
                raise ValueError(f"Invalid selection range: {token}")
            for idx in range(start - 1, end):
                acc = str(records[idx].get("run_accession", ""))
                if acc not in seen:
                    seen.add(acc)
                    chosen.append(records[idx])
        elif token.isdigit():
            idx = int(token)
            if idx < 1 or idx > len(records):
                raise ValueError(f"Selection index out of range: {idx}")
            acc = str(records[idx - 1].get("run_accession", ""))
            if acc not in seen:
                seen.add(acc)
                chosen.append(records[idx - 1])
        elif token in by_acc:
            if token not in seen:
                seen.add(token)
                chosen.append(by_acc[token])
        else:
            raise ValueError(f"Unknown dataset selection token: {token}")
    return chosen


def _build_download_plan(
    records: list[dict[str, Any]],
    output_dir: Path,
    database: RunDatabase,
    config: dict[str, Any],
    batch_size: int,
    search_id: str,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    download_cfg = config.get("download", {})
    output_cfg = config.get("output", {})
    directory_template = output_cfg.get("directory_structure")
    skip_existing = bool(download_cfg.get("skip_existing", True))
    force_redownload = bool(download_cfg.get("force_redownload", False)) or not skip_existing
    ncbi_fallback = bool(download_cfg.get("ncbi_fallback", False))
    downloads = database.get_downloads(
        [str(r.get("run_accession", "")) for r in records if r.get("run_accession")]
    )

    plan_rows: list[dict[str, Any]] = []
    counts = {
        "already_valid": 0,
        "resumable_partial": 0,
        "retry_failed": 0,
        "new_download": 0,
        "unavailable": 0,
        "ena_direct": 0,
        "ncbi_sra_fallback": 0,
        "paired_end": 0,
        "single_end": 0,
    }
    estimated_total_bytes = 0
    estimated_remaining_bytes = 0
    staged_partial_bytes = 0
    unknown_size_runs = 0

    from urllib.parse import unquote, urlparse

    if __package__:
        from .modules.fastq_download import build_run_directory
    else:
        from modules.fastq_download import build_run_directory

    for record in records:
        acc = str(record.get("run_accession", "")).strip()
        prev = downloads.get(acc)
        links, _, sizes = _fastq_sources(record)
        run_dir = build_run_directory(output_dir, record, directory_template)
        run_bytes, run_unknown = _estimated_download_bytes([record])
        estimated_total_bytes += run_bytes
        if run_unknown:
            unknown_size_runs += 1

        layout = str(record.get("library_layout", "")).upper()
        if "PAIR" in layout:
            counts["paired_end"] += 1
        elif "SINGLE" in layout:
            counts["single_end"] += 1

        has_direct = bool(links)
        if has_direct:
            counts["ena_direct"] += 1
        elif ncbi_fallback:
            counts["ncbi_sra_fallback"] += 1

        partial_bytes = 0
        expected_filenames: list[str] = []
        for _, url in links:
            fname = unquote(Path(urlparse(url).path).name)
            if not fname:
                continue
            expected_filenames.append(fname)
            target = run_dir / fname
            for cand in (
                target.with_name(target.name + ".part"),
                target.with_name(f"{target.stem}.download{target.suffix}.part"),
                target.with_name(f"{target.stem}.restart{target.suffix}.part"),
            ):
                if cand.is_file():
                    partial_bytes += cand.stat().st_size
        staged_partial_bytes += partial_bytes

        prev_paths = [Path(p) for p in (prev["paths"] if prev else [])]
        if (
            not force_redownload
            and prev
            and prev["status"] == "downloaded"
            and prev_paths
            and all(p.is_file() and p.stat().st_size > 0 for p in prev_paths)
        ):
            action = "skip_existing_valid"
            counts["already_valid"] += 1
        elif not has_direct and not ncbi_fallback:
            action = "unavailable"
            counts["unavailable"] += 1
        elif partial_bytes > 0 or (prev and prev["status"] == "downloading"):
            action = "resume_partial"
            counts["resumable_partial"] += 1
            estimated_remaining_bytes += max(0, run_bytes - partial_bytes)
        elif prev and prev["status"] == "failed":
            action = "retry_failed"
            counts["retry_failed"] += 1
            estimated_remaining_bytes += run_bytes
        else:
            action = "redownload" if force_redownload and prev and prev["status"] == "downloaded" else "download"
            counts["new_download"] += 1
            estimated_remaining_bytes += run_bytes

        plan_rows.append(
            {
                "run_accession": acc,
                "organism": record.get("organism", ""),
                "country": record.get("country", ""),
                "platform": record.get("sequencing_platform", ""),
                "library_layout": record.get("library_layout", ""),
                "source_method": "ENA_DIRECT" if has_direct else ("NCBI_SRA" if ncbi_fallback else "UNAVAILABLE"),
                "planned_action": action,
                "target_directory": str(run_dir),
                "expected_filenames": ";".join(expected_filenames),
                "estimated_bytes": run_bytes,
                "known_size": not bool(run_unknown),
                "staged_partial_bytes": partial_bytes,
                "previous_status": prev["status"] if prev else "not_attempted",
            }
        )

    free_bytes = shutil.disk_usage(output_dir).free
    summary = {
        "search_id": search_id,
        "total_selected_runs": len(records),
        "actions": counts,
        "estimated_total_bytes": estimated_total_bytes,
        "estimated_remaining_bytes": estimated_remaining_bytes,
        "staged_partial_bytes": staged_partial_bytes,
        "unknown_size_runs": unknown_size_runs,
        "available_disk_bytes": free_bytes,
        "output_dir": str(output_dir),
        "directory_structure": resolve_directory_template(directory_template),
        "threads": int(download_cfg.get("threads", 4)),
        "batch_size": batch_size,
        "max_retries": int(download_cfg.get("max_retries", 5)),
        "skip_existing": skip_existing,
        "force_redownload": bool(download_cfg.get("force_redownload", False)),
        "ncbi_fallback": ncbi_fallback,
    }
    return summary, plan_rows


def _save_download_plan(
    summary: dict[str, Any],
    plan_rows: list[dict[str, Any]],
    output_dir: Path,
    search_id: str,
) -> tuple[Path, Path]:
    reports_dir = output_dir / "reports"
    reports_dir.mkdir(parents=True, exist_ok=True)
    json_path = reports_dir / f"download_plan_{search_id}.json"
    csv_path = reports_dir / f"download_plan_{search_id}.csv"
    json_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    pd.DataFrame(plan_rows).to_csv(csv_path, index=False)
    return json_path, csv_path


def _print_download_plan(summary: dict[str, Any], manifest_path: Path) -> None:
    actions = summary["actions"]
    print(
        f"\nDownload Plan (Search ID: {summary['search_id']}):\n"
        f"  Selected runs       : {summary['total_selected_runs']} "
        f"(paired={actions['paired_end']}, single={actions['single_end']})\n"
        f"  Breakdown           : new={actions['new_download']}, "
        f"resume_partial={actions['resumable_partial']}, "
        f"retry_failed={actions['retry_failed']}, "
        f"skip_existing_valid={actions['already_valid']}, "
        f"unavailable={actions['unavailable']}\n"
        f"  Retrieval sources   : ENA_direct={actions['ena_direct']}, "
        f"NCBI_SRA_fallback={actions['ncbi_sra_fallback']}\n"
        f"  Estimated remaining : {summary['estimated_remaining_bytes']} bytes "
        f"(total={summary['estimated_total_bytes']} bytes, "
        f"staged={summary['staged_partial_bytes']} bytes, "
        f"unknown_sizes={summary['unknown_size_runs']})\n"
        f"  Available disk      : {summary['available_disk_bytes']} bytes\n"
        f"  Output directory    : {summary['output_dir']}\n"
        f"  Directory template  : {summary['directory_structure']}\n"
        f"  Concurrency/retries : threads={summary['threads']}, "
        f"batch_size={summary['batch_size']}, max_retries={summary['max_retries']}\n"
        f"  Manifest            : {manifest_path}"
    )


def _is_download_approved(
    args: argparse.Namespace,
    config: dict[str, Any],
    prompt_message: str,
) -> bool:
    if args.yes or bool(config.get("download", {}).get("auto_approve", False)):
        return True
    if not sys.stdin.isatty():
        raise ValueError(
            "Download requires explicit approval (--yes or interactive confirmation)."
        )
    return input(prompt_message).strip().lower() in {"y", "yes"}


def _apply_retry_failed_filter(
    records: list[dict[str, Any]], database: RunDatabase
) -> list[dict[str, Any]]:
    downloads = database.get_downloads(
        [str(row.get("run_accession", "")) for row in records if row.get("run_accession")]
    )
    filtered: list[dict[str, Any]] = []
    for row in records:
        acc = str(row.get("run_accession", ""))
        prev = downloads.get(acc)
        if not prev or prev["status"] != "downloaded":
            filtered.append(row)
        else:
            paths = [Path(p) for p in prev.get("paths", [])]
            if not paths or not all(p.is_file() and p.stat().st_size > 0 for p in paths):
                filtered.append(row)
    return filtered


def _execute_downloads(
    config: dict[str, Any],
    args: argparse.Namespace,
    database: RunDatabase,
    output_dir: Path,
    search_id: str,
    all_records: list[dict[str, Any]],
    download_records: list[dict[str, Any]],
    discovered_count: int,
    excluded_records: list[dict[str, Any]],
    logger: logging.Logger,
) -> int:
    download_cfg = config.get("download", {})
    batch_size = int(download_cfg.get("batch_size", 50))
    manager = FastqDownloadManager(
        output_dir=output_dir,
        database=database,
        threads=int(download_cfg.get("threads", 4)),
        retries=int(download_cfg.get("max_retries", 5)),
        connect_timeout=float(download_cfg.get("connect_timeout_seconds", 30)),
        read_timeout=float(download_cfg.get("read_timeout_seconds", 600)),
        backoff_initial=float(download_cfg.get("backoff_initial_seconds", 1)),
        backoff_max=float(download_cfg.get("backoff_max_seconds", 30)),
        directory_template=config.get("output", {}).get("directory_structure"),
        force_redownload=bool(download_cfg.get("force_redownload", False)),
        skip_existing=bool(download_cfg.get("skip_existing", True)),
        retry_policy=RetryPolicy.from_config(
            download_cfg,
            backoff_initial=float(download_cfg.get("backoff_initial_seconds", 1)),
            backoff_max=float(download_cfg.get("backoff_max_seconds", 30)),
        ),
        sra_converter=(
            _create_sra_converter(config, output_dir)
            if download_cfg.get("ncbi_fallback", False)
            else None
        ),
    )
    results = _download_in_batches(
        manager, download_records, batch_size, output_dir, logger
    )
    download_log = output_dir / "reports" / (
        f"download_log_{search_id}_"
        f"{datetime.now(timezone.utc):%Y%m%dT%H%M%S%fZ}.csv"
    )
    write_download_results(results, download_log)

    result_by_accession = {result["run_accession"]: result for result in results}
    for record in all_records:
        result = result_by_accession.get(record["run_accession"])
        if result:
            record["download_status"] = result["status"]
            record["download_paths"] = result.get("paths", [])
            record["fastq_filenames"] = [
                Path(path).name for path in result.get("paths", [])
            ]
            record["downloaded_file_sizes"] = [
                Path(path).stat().st_size if Path(path).is_file() else None
                for path in result.get("paths", [])
            ]
            record["download_checksums"] = result.get("checksums", [])
            record["download_date"] = result.get("download_date", "")
            record["download_source"] = result.get("download_source", "ENA")
            record["conversion_log"] = result.get("conversion_log", "")
            record["sra_archive"] = result.get("sra_archive", "")
    database.upsert_runs(all_records)
    database.update_search_run_metadata(search_id, all_records)
    _write_metadata(all_records, output_dir)

    downloaded_rows = [
        record for record in all_records if record.get("download_status") == "downloaded"
    ]
    downloaded = pd.DataFrame(downloaded_rows)
    if downloaded.empty:
        downloaded = pd.DataFrame(
            columns=[
                "run_accession",
                "organism",
                "country",
                "sequencing_platform",
                "library_layout",
                "download_status",
                "download_paths",
                "download_checksums",
                "download_date",
            ]
        )
    metadata_dir = output_dir / "metadata"
    downloaded.to_csv(metadata_dir / "downloaded_metadata.csv", index=False)
    downloaded.to_csv(metadata_dir / "downloaded_metadata.tsv", sep="\t", index=False)
    downloaded.to_json(
        metadata_dir / "downloaded_metadata.json", orient="records", indent=2
    )
    try:
        downloaded.to_excel(metadata_dir / "downloaded_metadata.xlsx", index=False)
    except ImportError:
        logger.warning("Excel export skipped for downloaded metadata.")

    _write_reports(
        all_records,
        output_dir,
        discovered_count,
        len(excluded_records),
        database.get_potential_duplicates(),
        discovery_stats=config.get("discovery_run"),
    )

    summary = {
        "search_id": search_id,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "attempted_runs": len(results),
        "downloaded": sum(r["status"] == "downloaded" for r in results),
        "reused_existing": sum(bool(r.get("reused")) for r in results),
        "failed": sum(r["status"] == "failed" for r in results),
        "unavailable": sum(r["status"] == "unavailable" for r in results),
        "download_log": str(download_log),
    }
    reports_dir = output_dir / "reports"
    (reports_dir / f"download_summary_{search_id}.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    pd.DataFrame([summary]).to_csv(
        reports_dir / f"download_summary_{search_id}.csv", index=False
    )
    logger.info(
        "Download results: %d downloaded (%d reused), %d failed, %d unavailable",
        summary["downloaded"],
        summary["reused_existing"],
        summary["failed"],
        summary["unavailable"],
    )
    return 0


def run_pipeline(
    config: dict[str, Any],
    args: argparse.Namespace,
    resume_discovery_id: str | None = None,
) -> int:
    _apply_cli_overrides(config, args)
    log_dir = Path(config.get("output", {}).get("base_dir", ".")) / config.get(
        "output", {}
    ).get("log_dir", "logs")
    logger = setup_logging(log_dir, logging.DEBUG if args.verbose else logging.INFO)

    organism = config.get("organism", {})
    all_organisms = bool(organism.get("all_organisms", False))
    names = [] if all_organisms else [str(name) for name in organism.get("names", [])]
    taxids = [] if all_organisms else [int(value) for value in organism.get("taxids", [])]
    taxonomic_groups = organism.get("groups", {})
    selected_groups = organism.get("selected_groups", [])
    for group_name in selected_groups:
        group = taxonomic_groups.get(group_name)
        if not isinstance(group, dict):
            raise ValueError(f"Unknown user-defined taxonomic group: {group_name}")
        names.extend(str(name) for name in group.get("names", []))
        taxids.extend(int(value) for value in group.get("taxids", []))
    api = SequenceRepositoryClient(
        email=config["ncbi"].get("email", ""),
        api_key=config["ncbi"].get("api_key", ""),
        retries=int(config["ncbi"].get("max_retries", 5)),
        ena_requests_per_second=float(
            config.get("search", {}).get("ena_requests_per_second", 2)
        ),
        ncbi_requests_per_second=(
            float(config["search"]["ncbi_requests_per_second"])
            if config.get("search", {}).get("ncbi_requests_per_second") is not None
            else None
        ),
    )
    api.ena_lookup_batch_size = int(config.get("search", {}).get("ena_lookup_batch_size", 200))
    api.ncbi_history = str(config.get("search", {}).get("ncbi_history", "auto")).lower()
    if names:
        resolved = api.resolve_taxids(names)
        taxids.extend(resolved.values())
        organism["resolved_taxids"] = resolved
    taxids = list(dict.fromkeys(taxids))
    if not taxids and not organism.get("all_organisms"):
        raise ValueError("Configure organism.names/taxids or explicitly set all_organisms: true")

    output_dir = Path(config.get("output", {}).get("base_dir", "."))
    output_dir.mkdir(parents=True, exist_ok=True)
    database_path = output_dir / "database" / "runs.sqlite"
    database = RunDatabase(database_path)
    cache_key = api.search_cache_key(config, taxids)
    cache_ttl = float(config.get("search", {}).get("cache_ttl_hours", 24))
    exhaustive_mode = (
        config.get("search", {}).get("discovery_mode")
        == "exhaustive"
        or config.get("search", {}).get("max_results") is None
    )
    discovery_search_id = resume_discovery_id
    cached_records = (
        None
        if args.refresh or resume_discovery_id or exhaustive_mode
        else database.get_search_cache(cache_key, cache_ttl)
    )
    if resume_discovery_id:
        state = database.get_discovery_search(resume_discovery_id)
        if state is None:
            raise ValueError(f"Unknown resumable discovery search: {resume_discovery_id}")
        logger.info("Resuming discovery search %s.", resume_discovery_id)
        discovered_records = api.search(
            config,
            taxids,
            database=database,
            search_id=resume_discovery_id,
            resume=True,
        )
        discovery_stats = api.last_search_stats
        if not exhaustive_mode:
            database.set_search_cache(cache_key, discovered_records)
    elif cached_records is None:
        discovery_search_id = uuid.uuid4().hex[:12]
        logger.info("Starting discovery search %s.", discovery_search_id)
        discovered_records = api.search(
            config,
            taxids,
            database=database,
            search_id=discovery_search_id,
        )
        discovery_stats = getattr(
            api,
            "last_search_stats",
            {
                "requested_max_unique_runs": config.get("search", {}).get(
                    "max_results"
                ),
                "provider_records_retrieved": {
                    source: len(discovered_records)
                    if source in config.get("search", {}).get("sources", [])
                    else 0
                    for source in ("ENA", "NCBI")
                },
                "provider_pages_requested": {"ENA": 0, "NCBI": 0},
                "provider_api_requests": {"ENA": 0, "NCBI": 0},
                "provider_records_before_reconciliation": len(discovered_records),
                "duplicate_run_records_reconciled": 0,
                "unique_canonical_runs_before_limit": len(discovered_records),
                "unique_canonical_runs_returned": len(discovered_records),
                "metadata_retrieval_failures": sum(
                    row.get("metadata_status") == "METADATA_RETRIEVAL_FAILED"
                    for row in discovered_records
                ),
                "provider_limit_reached": {"ENA": None, "NCBI": None},
                "discovery_complete": None,
                "cached": False,
                "retrieval_stats_available": False,
            },
        )
        if not exhaustive_mode:
            database.set_search_cache(cache_key, discovered_records)
    else:
        discovered_records = cached_records
        discovery_stats = {
            "requested_max_unique_runs": config.get("search", {}).get("max_results"),
            "provider_records_retrieved": {"ENA": 0, "NCBI": 0},
            "provider_pages_requested": {"ENA": 0, "NCBI": 0},
            "provider_api_requests": {"ENA": 0, "NCBI": 0},
            "provider_records_before_reconciliation": 0,
            "duplicate_run_records_reconciled": 0,
            "unique_canonical_runs_before_limit": len(discovered_records),
            "unique_canonical_runs_returned": len(discovered_records),
            "metadata_retrieval_failures": sum(
                row.get("metadata_status") == "METADATA_RETRIEVAL_FAILED"
                for row in discovered_records
            ),
            "provider_limit_reached": {"ENA": None, "NCBI": None},
            "discovery_complete": None,
            "cached": True,
        }
        logger.info("Loaded %d discovered runs from the local search cache.", len(discovered_records))
    config["discovery_run"] = discovery_stats
    database.upsert_runs(discovered_records)

    def discovery_status_events():
        for row in discovered_records:
            accession = str(row.get("run_accession", ""))
            has_fastq = bool(
                str(row.get("fastq_ftp", "")).strip().lower()
                not in {"", "nan", "none", "na"}
                or row.get("ncbi_fastq_files")
            )
            yield accession, "DISCOVERED", {
                "sources": row.get("source_databases", [])
            }
            yield accession, "METADATA_RETRIEVED", {
                "metadata_status": row.get(
                    "metadata_status", "METADATA_RETRIEVED"
                )
            }
            if has_fastq:
                yield accession, "FASTQ_AVAILABLE", {
                    "source": "repository_metadata"
                }

    database.record_statuses(discovery_status_events())
    records, excluded_records = filter_records(
        discovered_records, config, include_excluded=True
    )
    discovered_count = len(discovered_records)
    del discovered_records
    discovery_stats["unique_canonical_runs_returned"] = len(records)
    discovery_stats["selected_run_memberships_by_provider"] = {
        provider: sum(
            provider in set(row.get("source_databases", []))
            for row in records
        )
        for provider in ("ENA", "NCBI")
    }
    logger.info(
        "Discovery retrieved %s provider records and returned %s matching unique runs "
        "(limit=%s, cached=%s).",
        sum(discovery_stats["provider_records_retrieved"].values()),
        discovery_stats["unique_canonical_runs_returned"],
        discovery_stats["requested_max_unique_runs"],
        discovery_stats["cached"],
    )
    if excluded_records:
        database.record_statuses(
            [
                (
                    str(row.get("run_accession", "")),
                    "EXCLUDED",
                    {"reason": row.get("search_exclusion_reason", "")},
                )
                for row in excluded_records
            ]
        )
    previous_downloads = database.get_downloads(
        [str(record["run_accession"]) for record in records]
    )
    for record in records:
        record["fastq_available"] = bool(
            str(record.get("fastq_ftp", "")).strip()
            and str(record.get("fastq_ftp", "")).strip().lower() not in {"nan", "none"}
        ) or bool(record.get("ncbi_fastq_files"))
        record["ncbi_sra_fallback_possible"] = bool(
            config.get("download", {}).get("ncbi_fallback", False)
        )
        record["fastq_availability_status"] = (
            "ENA_FASTQ"
            if str(record.get("fastq_ftp", "")).strip()
            and str(record.get("fastq_ftp", "")).strip().lower() not in {"nan", "none"}
            else "NCBI_FASTQ_METADATA"
            if record.get("ncbi_fastq_files")
            else "NCBI_SRA_CONVERSION_POSSIBLE"
            if record["ncbi_sra_fallback_possible"]
            else "unavailable"
        )
        previous_download = previous_downloads.get(record["run_accession"])
        record["download_status"] = (
            previous_download["status"] if previous_download else "not_attempted"
        )
        record["download_paths"] = (
            previous_download["paths"] if previous_download else []
        )
        record["fastq_filenames"] = [
            Path(path).name for path in record["download_paths"]
        ]
        record["downloaded_file_sizes"] = [
            Path(path).stat().st_size if Path(path).is_file() else None
            for path in record["download_paths"]
        ]
        record["download_checksums"] = (
            previous_download["checksums"] if previous_download else []
        )
        record["download_date"] = (
            previous_download["download_date"] if previous_download else ""
        )
    selected_runs = _load_selected_runs(args, config)
    if selected_runs:
        found_runs = {row.get("run_accession") for row in records}
        missing_runs = selected_runs - found_runs
        if missing_runs:
            raise ValueError(
                "Selected run accession(s) are not in the filtered search results: "
                + ", ".join(sorted(missing_runs))
            )
        download_records = [
            row for row in records if row.get("run_accession") in selected_runs
        ]
    else:
        download_records = list(records)

    database.upsert_runs(records)
    search_id = database.save_search(
        config, records, excluded_records, search_id=discovery_search_id
    )
    _write_metadata(records, output_dir)
    _write_reports(
        records,
        output_dir,
        discovered_count,
        len(excluded_records),
        database.get_potential_duplicates(),
        discovery_stats,
    )
    pd.DataFrame(excluded_records).to_csv(
        output_dir / "reports" / "excluded_runs.csv", index=False
    )
    _reproducibility_record(config, output_dir, search_id)

    logger.info("Search ID: %s", search_id)
    logger.info("Found %d unique matching runs.", len(records))
    preview_columns = [
        key
        for key in (
            "run_accession",
            "organism",
            "country",
            "sequencing_platform",
            "instrument_model",
            "library_layout",
            "fastq_ftp",
        )
        if any(key in row for row in records)
    ]
    if records:
        print("\nMatching-run preview (up to 20):")
        print(pd.DataFrame(records)[preview_columns].head(20).to_string(index=False))
    else:
        print("No matching runs found.")

    if (not args.download and not getattr(args, "plan_only", False)) or args.metadata_only or not download_records:
        return 0
    if getattr(args, "interactive_select", False) and not selected_runs:
        download_records = _interactive_select_runs(download_records)
        if not download_records:
            logger.info("No datasets selected; download skipped.")
            return 0
    if bool(config.get("download", {}).get("retry_failed", False)):
        download_records = _apply_retry_failed_filter(download_records, database)
        if not download_records:
            logger.info("All selected datasets are already downloaded and valid.")
            return 0

    batch_size = int(config.get("download", {}).get("batch_size", 50))
    plan_summary, plan_rows = _build_download_plan(
        download_records, output_dir, database, config, batch_size, search_id
    )
    manifest_path = _ensure_download_manifest(records, output_dir, search_id)
    _save_download_plan(plan_summary, plan_rows, output_dir, search_id)
    _print_download_plan(plan_summary, manifest_path)
    logger.info(
        "Download plan: %d runs, estimated %d remaining bytes (%d total), "
        "%d unknown sizes; manifest: %s; available disk: %d bytes; batch size: %d.",
        len(download_records),
        plan_summary["estimated_remaining_bytes"],
        plan_summary["estimated_total_bytes"],
        plan_summary["unknown_size_runs"],
        manifest_path,
        plan_summary["available_disk_bytes"],
        batch_size,
    )
    if getattr(args, "plan_only", False):
        logger.info("Plan-only mode enabled; no downloads were started.")
        return 0
    effective_force = bool(config.get("download", {}).get("force_redownload", False)) or not bool(
        config.get("download", {}).get("skip_existing", True)
    )
    required_bytes = (
        plan_summary["estimated_total_bytes"]
        if effective_force
        else plan_summary["estimated_remaining_bytes"]
    )
    if required_bytes > plan_summary["available_disk_bytes"]:
        raise OSError(
            f"Estimated FASTQ storage ({required_bytes} bytes) "
            f"exceeds available disk space ({plan_summary['available_disk_bytes']} bytes)"
        )
    if not _is_download_approved(
        args,
        config,
        f"\nProceed with downloading {len(download_records)} selected runs "
        f"(estimated {required_bytes} bytes; "
        f"{plan_summary['unknown_size_runs']} unknown sizes) "
        f"in batches of {batch_size}? [y/N] ",
    ):
        logger.info("Download cancelled by user; metadata and preview were saved.")
        return 0

    return _execute_downloads(
        config=config,
        args=args,
        database=database,
        output_dir=output_dir,
        search_id=search_id,
        all_records=records,
        download_records=download_records,
        discovered_count=discovered_count,
        excluded_records=excluded_records,
        logger=logger,
    )


def _run_saved_command(config: dict[str, Any], args: argparse.Namespace) -> int:
    batch_size = _apply_download_overrides(config, args)
    output_dir = Path(config.get("output", {}).get("base_dir", "."))
    output_dir.mkdir(parents=True, exist_ok=True)
    database = RunDatabase(output_dir / "database" / "runs.sqlite")

    search_id = args.search_id
    if not search_id and getattr(args, "latest", False):
        latest = database.get_latest_search()
        if latest is None:
            raise ValueError("No saved searches exist in the database.")
        search_id = latest["search_id"]

    if args.command == "status":
        if search_id:
            saved = database.get_search(search_id)
            discovery = database.get_discovery_search(search_id)
            if saved is None and discovery is not None:
                print(json.dumps(discovery, indent=2))
                return 0
            if saved is None:
                raise ValueError(f"Unknown search ID: {search_id}")
            accessions = [str(row["run_accession"]) for row in saved["records"]]
            downloads = database.get_downloads(accessions)
            print(
                json.dumps(
                    {
                        "search_id": search_id,
                        "discovery": discovery,
                        "downloads": downloads,
                    },
                    indent=2,
                )
            )
        else:
            print(
                json.dumps(
                    {
                        "recent_searches": database.list_searches(),
                        "downloads": database.get_all_downloads(),
                    },
                    indent=2,
                )
            )
        return 0

    if args.command == "resume" and search_id:
        discovery = database.get_discovery_search(search_id)
        if discovery and (
            discovery["status"] in {
                "PARTIAL", "INTERRUPTED", "FAILED", "INCOMPLETE"
            }
            or database.get_search(search_id) is None
        ):
            original_config = discovery["query"]
            original_config.setdefault("output", {})["base_dir"] = str(output_dir)
            return run_pipeline(
                original_config,
                args,
                resume_discovery_id=search_id,
            )

    if not search_id:
        raise ValueError(
            f"The {args.command} command requires --search-id (or --latest)"
        )
    saved = database.get_search(search_id)
    if saved is None:
        raise ValueError(f"Unknown search ID: {search_id}")
    records = saved["records"]
    excluded = saved["excluded"]
    if args.command == "preview":
        selected = _load_selected_runs(args, config)
        preview_records = list(records)
        if selected:
            known = {str(row.get("run_accession", "")) for row in records}
            missing = selected - known
            if missing:
                raise ValueError("Selected runs are not in this search: " + ", ".join(sorted(missing)))
            preview_records = [row for row in records if str(row.get("run_accession", "")) in selected]
        if bool(config.get("download", {}).get("retry_failed", False)):
            preview_records = _apply_retry_failed_filter(preview_records, database)
        downloads = database.get_downloads(
            [str(row.get("run_accession", "")) for row in preview_records if row.get("run_accession")]
        )
        for row in preview_records:
            state = downloads.get(str(row.get("run_accession", "")))
            if state:
                row["download_status"] = state["status"]
        print(f"Search {search_id}: {len(preview_records)} selected/matching runs (total saved={len(records)})")
        estimated_bytes, unknown_size_runs = _estimated_download_bytes(preview_records)
        print(
            f"Estimated FASTQ storage: {estimated_bytes} bytes "
            f"({unknown_size_runs} runs have unknown sizes)"
        )
        if preview_records:
            columns = [
                key for key in (
                    "run_accession", "organism", "country", "sequencing_platform",
                    "instrument_model", "library_layout", "download_status", "fastq_ftp",
                )
                if any(key in row for row in preview_records)
            ]
            print(pd.DataFrame(preview_records)[columns].head(50).to_string(index=False))
            plan_summary, plan_rows = _build_download_plan(
                preview_records, output_dir, database, config, batch_size, str(search_id)
            )
            manifest_path = _ensure_download_manifest(saved["records"], output_dir, str(search_id))
            _save_download_plan(plan_summary, plan_rows, output_dir, str(search_id))
            _print_download_plan(plan_summary, manifest_path)
        return 0
    if args.command in {"metadata", "qc", "report"}:
        downloads = database.get_downloads(
            [str(row["run_accession"]) for row in records]
        )
        for row in records:
            state = downloads.get(str(row["run_accession"]))
            if state:
                row["download_status"] = state["status"]
                row["download_paths"] = state["paths"]
                row["download_checksums"] = state["checksums"]
        _write_metadata(records, output_dir)
        _write_reports(
            records,
            output_dir,
            len(records) + len(excluded),
            len(excluded),
            database.get_potential_duplicates(),
            saved["query"].get("discovery_run"),
        )
        if args.command == "metadata":
            print(output_dir / "metadata" / "all_runs_metadata.csv")
        else:
            print(output_dir / "reports" / "qc_summary.json")
        return 0

    if args.command == "validate":
        selected = _load_selected_runs(args, config)
        target_records = records
        if selected:
            known = {str(row.get("run_accession", "")) for row in records}
            missing = selected - known
            if missing:
                raise ValueError(
                    "Selected runs are not in this search: " + ", ".join(sorted(missing))
                )
            target_records = [
                row for row in records if str(row.get("run_accession", "")) in selected
            ]
        validation_results = validate_downloaded_runs(target_records, database=database)
        downloads = database.get_downloads(
            [str(row["run_accession"]) for row in records if row.get("run_accession")]
        )
        for row in records:
            state = downloads.get(str(row.get("run_accession", "")))
            if state:
                row["download_status"] = state["status"]
                row["download_paths"] = state["paths"]
                row["download_checksums"] = state["checksums"]
        database.upsert_runs(records)
        database.update_search_run_metadata(str(search_id), records)
        _write_metadata(records, output_dir)
        _write_reports(
            records,
            output_dir,
            len(records) + len(excluded),
            len(excluded),
            database.get_potential_duplicates(),
            saved["query"].get("discovery_run"),
        )
        reports_dir = output_dir / "reports"
        reports_dir.mkdir(parents=True, exist_ok=True)
        csv_path = reports_dir / f"validation_report_{search_id}.csv"
        json_path = reports_dir / f"validation_report_{search_id}.json"
        pd.DataFrame(validation_results).to_csv(csv_path, index=False)
        json_path.write_text(json.dumps(validation_results, indent=2), encoding="utf-8")
        print(json.dumps(
            {
                "search_id": search_id,
                "checked": len(validation_results),
                "valid": sum(1 for r in validation_results if r["valid"]),
                "invalid_or_missing": sum(
                    1
                    for r in validation_results
                    if r["validation_status"] in {"invalid", "missing_files", "empty_file", "failed", "incomplete_transfer"}
                ),
                "not_downloaded": sum(
                    1 for r in validation_results if r["validation_status"] == "not_downloaded"
                ),
                "unavailable": sum(
                    1 for r in validation_results if r["validation_status"] == "unavailable"
                ),
                "report_csv": str(csv_path),
                "report_json": str(json_path),
            },
            indent=2,
        ))
        return 0

    if args.command in {"download", "resume"}:
        log_dir = output_dir / config.get("output", {}).get("log_dir", "logs")
        logger = setup_logging(log_dir, logging.DEBUG if args.verbose else logging.INFO)
        selected = _load_selected_runs(args, config)
        download_records = list(records)
        if selected:
            known = {str(row.get("run_accession", "")) for row in records}
            missing = selected - known
            if missing:
                raise ValueError("Selected runs are not in this search: " + ", ".join(sorted(missing)))
            download_records = [row for row in records if str(row.get("run_accession", "")) in selected]
        elif getattr(args, "interactive_select", False):
            download_records = _interactive_select_runs(download_records)
            if not download_records:
                print("No datasets selected; download skipped.")
                return 0
        if bool(config.get("download", {}).get("retry_failed", False)):
            download_records = _apply_retry_failed_filter(download_records, database)
            if not download_records:
                print("All selected datasets are already downloaded and valid.")
                return 0

        plan_summary, plan_rows = _build_download_plan(
            download_records, output_dir, database, config, batch_size, str(search_id)
        )
        manifest_path = _ensure_download_manifest(
            saved["records"], output_dir, str(search_id)
        )
        _save_download_plan(plan_summary, plan_rows, output_dir, str(search_id))
        _print_download_plan(plan_summary, manifest_path)
        if getattr(args, "plan_only", False):
            return 0
        effective_force = bool(config.get("download", {}).get("force_redownload", False)) or not bool(
            config.get("download", {}).get("skip_existing", True)
        )
        required_bytes = (
            plan_summary["estimated_total_bytes"]
            if effective_force
            else plan_summary["estimated_remaining_bytes"]
        )
        if required_bytes > plan_summary["available_disk_bytes"]:
            raise OSError(
                f"Estimated FASTQ storage ({required_bytes} bytes) exceeds "
                f"available disk space ({plan_summary['available_disk_bytes']} bytes)"
            )
        if not _is_download_approved(
            args,
            config,
            f"\nDownload or resume {len(download_records)} runs "
            f"(estimated {required_bytes} bytes) in batches of "
            f"{batch_size}? [y/N] ",
        ):
            return 0
        _execute_downloads(
            config=config,
            args=args,
            database=database,
            output_dir=output_dir,
            search_id=str(search_id),
            all_records=records,
            download_records=download_records,
            discovered_count=len(records) + len(excluded),
            excluded_records=excluded,
            logger=logger,
        )
        latest_downloads = database.get_downloads(
            [str(r.get("run_accession", "")) for r in download_records if r.get("run_accession")]
        )
        output_results = [
            {"run_accession": str(r.get("run_accession", "")), **(latest_downloads.get(str(r.get("run_accession", "")), {}))}
            for r in download_records
        ]
        print(json.dumps(output_results, indent=2, default=str))
        return 0
    raise ValueError(f"Unsupported command: {args.command}")


def _has_search_criteria(config: dict[str, Any], args: argparse.Namespace) -> bool:
    if any(
        (
            getattr(args, "organisms", None),
            getattr(args, "taxids", None),
            getattr(args, "taxonomic_groups", None),
            getattr(args, "all_organisms", False),
        )
    ):
        return True
    org = config.get("organism", {})
    return bool(
        org.get("names")
        or org.get("taxids")
        or org.get("selected_groups")
        or org.get("all_organisms")
    )


def main(argv: list[str] | None = None) -> int:
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    if raw_argv and raw_argv[0] == "resources":
        return resource_manager.main(raw_argv[1:])
    if raw_argv and raw_argv[0] == "genomes":
        if __package__:
            from .modules.adapters.workflow import main as genomes_main
        else:
            from modules.adapters.workflow import main as genomes_main
        return genomes_main(raw_argv[1:])
    args = _parser().parse_args(argv)
    try:
        config = _load_config(args.config)
        if args.command == "config":
            print(yaml.safe_dump(config, sort_keys=False), end="")
            return 0
        if args.command == "download" and not args.search_id and not getattr(args, "latest", False):
            if _has_search_criteria(config, args):
                args.download = True
                return run_pipeline(config, args)
        if args.command == "preview" and not args.search_id and not getattr(args, "latest", False):
            if _has_search_criteria(config, args):
                args.metadata_only = True
                args.download = False
                return run_pipeline(config, args)
        if args.command in {"preview", "download", "resume", "metadata", "qc", "report", "validate", "status"}:
            return _run_saved_command(config, args)
        if args.command == "update":
            args.refresh = True
        return run_pipeline(config, args)
    except KeyboardInterrupt:
        logging.getLogger("WGSDataPipeline").warning(
            "Interrupted. Completed files and database state are preserved."
        )
        return 130
    except Exception:
        logging.getLogger("WGSDataPipeline").exception("Pipeline failed")
        return 1


if __name__ == "__main__":
    sys.exit(main())

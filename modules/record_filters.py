"""Record filtering shared by the CLI and every raw-read/genome adapter.

Pure functions over run-metadata dictionaries: platform / library / read-count / size filters,
partial-date interval matching with an explicit missing-date policy, and geography selection.
No CLI, network or database dependencies, so adapters can import it without touching pipeline.py.
"""

from __future__ import annotations

import calendar
import copy
import re
from datetime import datetime
from typing import Any

from .geography import iter_records_by_geography, resolve_geography_selection

_DATE_FIELDS = {
    "collection": ("collection_date",),
    "submission": ("submission_date", "submitted"),
    "release": ("release_date", "first_public_date", "first_public"),
    "update": ("last_update_date", "last_updated", "update_date"),
}


def _record_date(record: dict[str, Any], date_field: str) -> object:
    return next(
        (record[key] for key in _DATE_FIELDS[date_field] if record.get(key)),
        "",
    )


def _matches_platform(record: dict[str, Any], selected: list[str]) -> bool:
    fields = " ".join(
        str(record.get(key, ""))
        for key in (
            "platform_family",
            "sequencing_platform",
            "instrument_platform",
        )
    ).casefold().replace("_", " ")
    return any(
        str(value).casefold().replace("_", " ") in fields
        for value in selected
        if str(value).strip()
    )


def _numeric(record: dict[str, Any], *fields: str) -> float | None:
    for field in fields:
        value = str(record.get(field, "")).replace(",", "").strip()
        if value:
            try:
                return float(value)
            except ValueError:
                continue
    return None


def _filter_records(records: list[dict[str, Any]], config: dict[str, Any]) -> list[dict[str, Any]]:
    search = config.get("search", {})
    geography = config.get("geography", {})
    filters = config.get("filters", {})

    located = iter_records_by_geography(
        records,
        countries=resolve_geography_selection(geography),
        publication_evidence_file=geography.get("publication_evidence_file"),
    )
    selected_platforms = search.get("platforms") or []
    selected_models = [str(value).casefold() for value in search.get("instrument_models", [])]
    selected_technologies = [
        str(value).casefold()
        for value in search.get("sequencing_technologies", [])
    ]
    selected_instrument_platforms = [
        str(value).casefold()
        for value in search.get("instrument_platforms", [])
    ]
    layout = str(search.get("library_layout", "ANY")).upper()
    strategy = str(search.get("library_strategy", "")).casefold()
    strategies = [str(value).casefold() for value in search.get("library_strategies", [])]
    library_source = str(search.get("library_source", "")).casefold()
    library_selection = str(search.get("library_selection", "")).casefold()
    result: list[dict[str, Any]] = []

    for record in located:
        if strategy and str(record.get("library_strategy", "")).casefold() != strategy:
            continue
        if strategies and str(record.get("library_strategy", "")).casefold() not in strategies:
            continue
        if selected_platforms and not _matches_platform(record, selected_platforms):
            continue
        technology = str(record.get("sequencing_technology", "UNKNOWN")).casefold()
        if selected_technologies and not any(
            value in technology for value in selected_technologies
        ):
            continue
        instrument_platform = str(
            record.get("instrument_platform", record.get("sequencing_platform", ""))
        ).casefold()
        if selected_instrument_platforms and not any(
            value in instrument_platform for value in selected_instrument_platforms
        ):
            continue
        model = str(record.get("instrument_model", "")).casefold()
        if selected_models and not any(value in model for value in selected_models):
            continue
        if library_source and str(record.get("library_source", "")).casefold() != library_source:
            continue
        if library_selection and str(
            record.get("library_selection", "")
        ).casefold() != library_selection:
            continue
        record_layout = str(record.get("library_layout", "")).upper()
        if layout == "PAIRED" and "PAIR" not in record_layout:
            continue
        if layout == "SINGLE" and "SINGLE" not in record_layout:
            continue
        fastq_links = str(record.get("fastq_ftp", "")).strip().lower()
        has_direct_fastq = (
            fastq_links not in {"", "nan", "none", "na", "n/a"}
            or bool(record.get("ncbi_fastq_files"))
        )
        has_sra_fallback = (
            config.get("download", {}).get("ncbi_fallback", False)
        )
        if search.get("exclude_missing_fastq") and not (
            has_direct_fastq or has_sra_fallback
        ):
            continue

        read_count = _numeric(record, "read_count", "spots")
        if filters.get("min_read_count") is not None:
            if read_count is None or read_count < float(filters["min_read_count"]):
                continue
        if filters.get("max_read_count") is not None:
            if read_count is not None and read_count > float(filters["max_read_count"]):
                continue
        if filters.get("exclude_zero_reads") and read_count is not None and read_count <= 0:
            continue

        read_length = _numeric(record, "avg_read_length", "read_length", "avgLength")
        min_length, max_length = filters.get("min_read_length"), filters.get("max_read_length")
        if min_length is not None and (read_length is None or read_length < float(min_length)):
            continue
        if max_length is not None and (read_length is None or read_length > float(max_length)):
            continue

        size = _size_bytes(record)
        min_size, max_size = filters.get("min_file_size"), filters.get("max_file_size")
        if min_size is not None and (size is None or size < float(min_size)):
            continue
        if max_size is not None and size is not None and size > float(max_size):
            continue

        missing_policy = str(
            config.get("date_filter", {}).get("missing", "exclude")
        ).lower()
        date_matches = True
        for field in ("collection", "submission", "release", "update"):
            start = filters.get(f"{field}_date_from")
            end = filters.get(f"{field}_date_to")
            if not (start or end):
                continue
            value = _record_date(record, field)
            if not value and missing_policy == "include":
                continue
            if not _date_matches(value, start, end):
                date_matches = False
                break
        if not date_matches:
            continue
        result.append(record)

    maximum = search.get("max_results")
    return result[: int(maximum)] if maximum is not None else result


def _size_bytes(record: dict[str, Any]) -> float | None:
    for field in ("size_bytes", "fastq_bytes"):
        raw = str(record.get(field, "")).strip()
        if raw:
            values = [value.strip().replace(",", "") for value in raw.split(";")]
            if all(value.replace(".", "", 1).isdigit() for value in values if value):
                return sum(float(value) for value in values if value)
    ncbi_files = record.get("ncbi_fastq_files")
    if isinstance(ncbi_files, list) and ncbi_files:
        file_sizes = [
            str(item.get("size", item.get("filesize", ""))).strip()
            for item in ncbi_files
            if isinstance(item, dict)
        ]
        if file_sizes and all(v.isdigit() for v in file_sizes):
            return float(sum(int(v) for v in file_sizes))
    size_mb = _numeric(record, "size_mb")
    return size_mb * 1024 * 1024 if size_mb is not None else None


def _normalize_date(value: object, upper_bound: bool = False) -> str | None:
    text = str(value or "").strip()
    if not text:
        return None
    if "/" in text and not re.fullmatch(r"\d{4}/\d{2}(?:/\d{2})?", text):
        parts = [part.strip() for part in text.split("/") if part.strip()]
        if len(parts) == 2:
            return _normalize_date(
                parts[1] if upper_bound else parts[0], upper_bound=upper_bound
            )
    slash_match = re.fullmatch(r"(\d{4})/(\d{2})(?:/(\d{2}))?", text)
    if slash_match:
        y, m, d = slash_match.groups()
        text = f"{y}-{m}-{d}" if d else f"{y}-{m}"
    match = re.fullmatch(r"(\d{4})(?:-(\d{2})(?:-(\d{2}))?)?", text)
    if not match:
        for fmt in ("%d-%b-%Y", "%d %b %Y"):
            try:
                return datetime.strptime(text, fmt).strftime("%Y-%m-%d")
            except ValueError:
                continue
        for fmt in ("%b-%Y", "%b %Y"):
            try:
                parsed = datetime.strptime(text, fmt)
                final_day = calendar.monthrange(parsed.year, parsed.month)[1]
                return (
                    f"{parsed.year:04d}-{parsed.month:02d}-{final_day:02d}"
                    if upper_bound
                    else f"{parsed.year:04d}-{parsed.month:02d}-01"
                )
            except ValueError:
                continue
        return text[:10] if re.match(r"\d{4}-\d{2}-\d{2}", text) else None
    year, month, day = match.groups()
    if month is None:
        return f"{year}-12-31" if upper_bound else f"{year}-01-01"
    if day is None:
        try:
            final_day = calendar.monthrange(int(year), int(month))[1]
        except ValueError:
            return None
        return f"{year}-{month}-{final_day:02d}" if upper_bound else f"{year}-{month}-01"
    try:
        datetime(int(year), int(month), int(day))
    except ValueError:
        return None
    return f"{year}-{month}-{day}"


def _date_matches(
    value: object,
    start: object | None,
    end: object | None,
) -> bool:
    record_start = _normalize_date(value)
    record_end = _normalize_date(value, upper_bound=True)
    if start:
        start_bound = _normalize_date(start)
        if not record_end or record_end < (start_bound or str(start)):
            return False
    if end:
        end_bound = _normalize_date(end, upper_bound=True)
        if not record_start or record_start > (end_bound or str(end)):
            return False
    return True


def filter_records(
    records: list[dict[str, Any]],
    config: dict[str, Any],
    include_excluded: bool = False,
) -> list[dict[str, Any]] | tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    matches = _filter_records(records, config)
    if not include_excluded:
        return matches

    max_results = config.get("search", {}).get("max_results")
    if max_results is not None:
        unbounded_config = copy.deepcopy(config)
        unbounded_config["search"]["max_results"] = None
        eligible = _filter_records(records, unbounded_config)
    else:
        eligible = matches
    eligible_accessions = {row.get("run_accession") for row in eligible}
    matching_accessions = {row.get("run_accession") for row in matches}
    excluded = []
    geography = config.get("geography", {})
    for row in iter_records_by_geography(
        records,
        publication_evidence_file=geography.get("publication_evidence_file"),
    ):
        accession = row.get("run_accession")
        if accession in matching_accessions:
            continue
        search_settings = config.get("search", {})
        platform_filters = (
            search_settings.get("platforms", [])
            or search_settings.get("instrument_platforms", [])
            or search_settings.get("sequencing_technologies", [])
            or search_settings.get("instrument_models", [])
        )
        platform_missing = str(row.get("platform_metadata_status", "")).upper() == "MISSING" or not any(
            str(row.get(key, "")).strip()
            for key in ("sequencing_platform", "instrument_platform", "instrument_model")
        )
        reason = (
            "exceeds_configured_max_results"
            if accession in eligible_accessions
            else "missing_platform_metadata"
            if platform_filters and platform_missing
            else "does_not_match_configured_filters"
        )
        excluded.append({**row, "search_exclusion_reason": reason})
    return matches, excluded


filter_run_rows = _filter_records   # public name for adapters

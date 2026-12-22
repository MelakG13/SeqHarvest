"""Adapter contract, search query model and shared local filtering."""

from __future__ import annotations

import abc
import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterator

from ..geography import resolve_geography_selection
from .dates import in_interval, parse_date_interval
from .schema import DATA_TYPES, StandardRecord

log = logging.getLogger("UniversalRetrieval")

REMOTE, LOCAL, UNSUPPORTED = "remote", "local", "unsupported"
# Remote filters are only a pre-filter for speed. Everything with a local equivalent is re-checked locally so that the
# user's missing-date policy and normalized-country matching are enforced identically for every repository.
TRUST_REMOTE = {"organism", "refseq_only", "reference_only", "assembly_level", "submission_date"}


@dataclass
class SearchQuery:
    names: list[str] = field(default_factory=list)
    taxids: list[int] = field(default_factory=list)
    all_organisms: bool = False
    countries: list[str] | None = None          # None = global
    data_types: list[str] = field(default_factory=lambda: ["genome"])
    collection_start: str | None = None
    collection_end: str | None = None
    submission_start: str | None = None
    submission_end: str | None = None
    update_start: str | None = None
    update_end: str | None = None
    missing_dates: str = "exclude"              # include | exclude records without a usable date
    missing_geography: str = "exclude"          # include | exclude records without a usable country (only when countries is set)
    platforms: list[str] = field(default_factory=list)
    library_strategies: list[str] = field(default_factory=list)
    hosts: list[str] = field(default_factory=list)
    isolation_sources: list[str] = field(default_factory=list)
    min_genome_length: int | None = None
    max_genome_length: int | None = None
    max_ambiguous_fraction: float | None = None
    min_completeness: float | None = None
    assembly_levels: list[str] = field(default_factory=list)
    refseq_only: bool = False
    reference_only: bool = False
    max_results: int | None = None
    include_restricted: bool = False            # only OPEN data unless explicitly allowed
    extra: dict[str, Any] = field(default_factory=dict)  # adapter-specific options

    @classmethod
    def from_config(cls, config: dict[str, Any], taxids: list[int] | None = None) -> "SearchQuery":
        org = config.get("organism", {}) or {}
        filters = config.get("filters", {}) or {}
        search = config.get("search", {}) or {}
        dates = config.get("dates", {}) or {}
        date_filter = config.get("date_filter", {}) or {}

        def pick(block: str, key: str, *legacy: Any):
            value = (dates.get(block, {}) or {}).get(key)
            return value if value not in (None, "") else next((v for v in legacy if v not in (None, "")), None)

        data_types = config.get("data_types") or ["genome"]
        unknown = set(data_types) - set(DATA_TYPES)
        if unknown:
            raise ValueError(f"Unknown data_types {sorted(unknown)}; choose from {DATA_TYPES}")
        def _as_list(v):
            return [v] if isinstance(v, str) else list(v or [])
        strategies = _as_list(search.get("library_strategies")) + _as_list(search.get("library_strategy"))
        strategies = [s for s in dict.fromkeys(str(x).strip() for x in strategies) if s]
        return cls(
            names=[str(n) for n in org.get("names", []) or []],
            taxids=[int(t) for t in (taxids if taxids is not None else org.get("taxids", []) or [])],
            all_organisms=bool(org.get("all_organisms")),
            countries=resolve_geography_selection(config.get("geography", {})),
            data_types=list(data_types),
            collection_start=pick("collection_date", "start", filters.get("collection_date_from")),
            collection_end=pick("collection_date", "end", filters.get("collection_date_to")),
            submission_start=pick("submission_date", "start", filters.get("submission_date_from"), filters.get("release_date_from")),
            submission_end=pick("submission_date", "end", filters.get("submission_date_to"), filters.get("release_date_to")),
            update_start=pick("last_updated", "start", filters.get("update_date_from")),
            update_end=pick("last_updated", "end", filters.get("update_date_to")),
            missing_dates=str(date_filter.get("missing", "exclude")).lower(),
            missing_geography=str((config.get("geography", {}) or {}).get("missing", "exclude")).lower(),
            platforms=[str(p) for p in (search.get("platforms") or []) + (search.get("instrument_platforms") or [])],
            library_strategies=[s.upper() for s in strategies],
            hosts=[str(h) for h in filters.get("host", []) or []] if isinstance(filters.get("host"), list) else ([str(filters["host"])] if filters.get("host") else []),
            isolation_sources=[str(h) for h in filters.get("isolation_source", []) or []] if isinstance(filters.get("isolation_source"), list) else ([str(filters["isolation_source"])] if filters.get("isolation_source") else []),
            min_genome_length=filters.get("min_genome_length"),
            max_genome_length=filters.get("max_genome_length"),
            max_ambiguous_fraction=filters.get("max_ambiguous_fraction"),
            min_completeness=filters.get("min_completeness"),
            assembly_levels=[str(x) for x in filters.get("assembly_level", []) or []],
            refseq_only=bool(filters.get("refseq_only")),
            reference_only=bool(filters.get("reference_only")),
            max_results=search.get("max_results"),
            include_restricted=bool(filters.get("include_restricted")),
            extra=dict(config.get("adapters", {}) or {}),
        )


@dataclass
class LookupResult:
    """Outcome of looking accessions up in one repository.

    found     - records located (only for the accessions asked for)
    not_found - the repository was queried successfully and has no such accession
    failed    - accession -> reason the repository could not be queried (never to be read as 'not found')"""
    found: list[StandardRecord] = field(default_factory=list)
    not_found: set[str] = field(default_factory=set)
    failed: dict[str, str] = field(default_factory=dict)
    truncated: dict[str, dict] = field(default_factory=dict)     # expansion only: accession -> stats of capped projects/samples
    stats: dict[str, dict] = field(default_factory=dict)         # expansion only: accession -> reported/retrieved/retained/excluded


class RepositoryAdapter(abc.ABC):
    """One adapter per repository. Subclasses must be independent of each other."""

    name: str = ""
    supported_data_types: tuple[str, ...] = ()
    #: filter name -> REMOTE (sent to the repository) | LOCAL (applied after retrieval) | UNSUPPORTED
    capabilities: dict[str, str] = {}
    requires_auth: bool = False
    terms_url: str = ""
    is_reads: bool = False           # raw-read repository (downloads go to raw_reads/, in batches)
    group_alias: bool = False        # a name that expands to several adapters; never searched itself in `all`

    def __init__(self, options: dict[str, Any] | None = None, email: str = ""):
        self.options = options or {}
        self.email = email
        self.notes: list[str] = []      # degradations/fallbacks used during search; reported per repository

    @abc.abstractmethod
    def search(self, query: SearchQuery) -> Iterator[StandardRecord]:
        """Yield records already restricted by every filter marked REMOTE; LOCAL filters are applied by the caller."""

    @abc.abstractmethod
    def download(self, record: StandardRecord, dest_dir: Path) -> StandardRecord:
        """Download the record's data; return it with file_path/file_size/checksum/download_status set."""

    def configure(self, config: dict[str, Any], output_dir: Path) -> None:
        """Hook for adapters that need the full configuration (default: nothing)."""

    def lookup_accessions(self, accessions: list[str], query: "SearchQuery") -> LookupResult:
        """Find specific accessions in this repository without the search filters (used for reconciliation).
        Adapters that cannot do this raise NotImplementedError and are reported as 'could not check'."""
        raise NotImplementedError(f"{self.name} does not support accession lookup")

    def expand_accessions(self, kind: str, accessions: list[str], query: "SearchQuery", max_runs: int) -> LookupResult:
        """All runs of the given BioProjects/BioSamples (expanded discovery). Unsupported by default."""
        raise NotImplementedError(f"{self.name} does not support {kind} expansion")

    def download_many(self, records: list[StandardRecord], dest_dir: Path) -> list[StandardRecord]:
        """Default: one by one into dest_dir/<country>. Adapters with batch managers override this."""
        return [self.download(r, Path(dest_dir) / (r.country or "Unknown_Country")) for r in records]

    def explain(self, query: SearchQuery) -> dict[str, str]:
        """Which active filters are remote vs local vs ignored for this repository."""
        active = active_filters(query)
        plan = {k: self.capabilities.get(k, LOCAL) for k in active}
        if query.countries is not None and query.missing_geography == "include" and plan.get("geography") == REMOTE:
            note = (f"geography.missing=include cannot be honoured by {self.name}: its server-side country filter never "
                    "returns records without a country. Records with no country from this repository are NOT included.")
            self.notes.append(note)
            plan["geography"] = "REMOTE (missing=include not satisfiable)"
        return plan


def active_filters(q: SearchQuery) -> list[str]:
    checks = {
        "organism": bool(q.names or q.taxids),
        "geography": q.countries is not None,
        "collection_date": bool(q.collection_start or q.collection_end),
        "submission_date": bool(q.submission_start or q.submission_end),
        "last_updated": bool(q.update_start or q.update_end),
        "platform": bool(q.platforms),
        "library_strategy": bool(q.library_strategies),
        "host": bool(q.hosts),
        "isolation_source": bool(q.isolation_sources),
        "genome_length": q.min_genome_length is not None or q.max_genome_length is not None,
        "ambiguous_fraction": q.max_ambiguous_fraction is not None,
        "completeness": q.min_completeness is not None,
        "assembly_level": bool(q.assembly_levels),
        "refseq_only": q.refseq_only,
        "reference_only": q.reference_only,
    }
    return [k for k, v in checks.items() if v]


def _contains_any(value: str, needles: list[str]) -> bool:
    low = (value or "").casefold()
    return any(n.casefold() in low for n in needles)


def _date_reason(value: str | None) -> str:
    """`missing` when there is no usable date (empty, 'unknown', 'not collected', garbage), else `out_of_range`."""
    return "missing" if parse_date_interval(value) is None else "out_of_range"


def local_filter_failure(rec: StandardRecord, q: SearchQuery, skip: set[str] | None = None) -> str | None:
    """Name of the first active filter the record fails (None = passes). Same rules for every repository."""
    skip = skip or set()
    if "geography" not in skip and q.countries is not None:
        if not rec.country:
            if q.missing_geography != "include":
                return "geography_no_country"
        elif rec.country not in set(q.countries):
            return "geography_other_country"
    if "collection_date" not in skip and (q.collection_start or q.collection_end):
        if not in_interval(rec.collection_date, q.collection_start, q.collection_end, q.missing_dates):
            return "collection_date_" + _date_reason(rec.collection_date)
    if "submission_date" not in skip and (q.submission_start or q.submission_end):
        if not in_interval(rec.submission_date or rec.release_date, q.submission_start, q.submission_end, q.missing_dates):
            return "submission_date_" + _date_reason(rec.submission_date or rec.release_date)
    if "last_updated" not in skip and (q.update_start or q.update_end):
        if not in_interval(rec.last_updated, q.update_start, q.update_end, q.missing_dates):
            return "last_updated_" + _date_reason(rec.last_updated)
    if "platform" not in skip and q.platforms and not _contains_any(
            (rec.sequencing_platform or rec.instrument_model).replace("_", " "), [p.replace("_", " ") for p in q.platforms]):
        return "platform"
    if "library_strategy" not in skip and q.library_strategies and rec.data_type == "raw_reads":
        if rec.library_strategy.upper() not in q.library_strategies:
            return "library_strategy"
    if "host" not in skip and q.hosts and not _contains_any(rec.host, q.hosts):
        return "host"
    if "isolation_source" not in skip and q.isolation_sources and not _contains_any(rec.isolation_source, q.isolation_sources):
        return "isolation_source"
    if "genome_length" not in skip:
        if q.min_genome_length is not None and (rec.genome_length is None or rec.genome_length < q.min_genome_length):
            return "genome_length"
        if q.max_genome_length is not None and (rec.genome_length is None or rec.genome_length > q.max_genome_length):
            return "genome_length"
    if "ambiguous_fraction" not in skip and q.max_ambiguous_fraction is not None:
        if rec.ambiguous_fraction is None or rec.ambiguous_fraction > q.max_ambiguous_fraction:
            return "ambiguous_fraction"
    if "completeness" not in skip and q.min_completeness is not None:
        if rec.completeness is None or rec.completeness < q.min_completeness:
            return "completeness"
    if "assembly_level" not in skip and q.assembly_levels and rec.assembly_level.casefold() not in {a.casefold().replace("_", " ") for a in q.assembly_levels}:
        return "assembly_level"
    return None


def passes_local_filters(rec: StandardRecord, q: SearchQuery, skip: set[str] | None = None) -> bool:
    """Apply every filter in `skip`-complement locally. Used for LOCAL capabilities and as a safety net."""
    return local_filter_failure(rec, q, skip) is None


def set_country(rec: StandardRecord, raw: str | None) -> None:
    """Normalize a repository country/geo_loc_name string; unrecognized stays blank (never guessed)."""
    from ..geography import _convert_country

    rec.country_raw = (raw or "").strip()
    country, continent = _convert_country(rec.country_raw) if rec.country_raw else (None, None)
    rec.country = country or ""
    rec.continent = continent or ""

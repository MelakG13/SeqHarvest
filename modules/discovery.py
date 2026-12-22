"""Streamed ENA and paginated NCBI SRA discovery with run reconciliation."""

from __future__ import annotations

import csv
import hashlib
import inspect
import io
import json
import logging
import re
import time
import xml.etree.ElementTree as ET
from typing import Any, Iterator

import requests

from . import entrez_paging
from .geography import (
    ena_country_terms,
    resolve_geography_selection,
    normalize_country_name,
)

ENA_URL = "https://www.ebi.ac.uk/ena/portal/api"
EUTILS_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ENA_FIELDS = ",".join(
    (
        "run_accession",
        "experiment_accession",
        "sample_accession",
        "secondary_sample_accession",
        "study_accession",
        "tax_id",
        "scientific_name",
        "library_strategy",
        "library_source",
        "library_selection",
        "library_layout",
        "instrument_platform",
        "instrument_model",
        "fastq_ftp",
        "fastq_md5",
        "fastq_bytes",
        "read_count",
        "base_count",
        "country",
        "collection_date",
        "collection_date_start",
        "collection_date_end",
        "first_public",
        "last_updated",
        "host",
        "host_scientific_name",
        "isolation_source",
        "strain",
        "isolate",
        "lat",
        "lon",
        "collected_by",
        "sample_title",
        "sample_description",
        "sample_alias",
        "experiment_title",
        "study_title",
        "tax_lineage",
    )
)

_PLATFORM_FAMILIES = (
    ("ILLUMINA", ("ILLUMINA", "NOVASEQ", "NEXTSEQ", "HISEQ", "MISEQ", "ISEQ")),
    ("OXFORD_NANOPORE", ("OXFORD NANOPORE", "MINION", "PROMETHION", "GRIDION")),
    ("PACBIO_SMRT", ("PACBIO", "PAC BIO", "SMRT", "SEQUEL", "REVIO")),
    ("ION_TORRENT", ("ION TORRENT", "ION PGM", "ION S5", "ION PROTON")),
    ("BGI_MGI", ("BGI", "MGI", "DNBSEQ")),
    ("LS454", ("454", "GS FLX")),
    ("ABI_SOLID", ("SOLID",)),
)


class ProviderResponseIncomplete(RuntimeError):
    """A provider page did not contain the records promised by its total."""


def _is_ncbi_history_error(message: str) -> bool:
    lowered = message.casefold()
    invalid_markers = ("expired", "invalid", "not found", "unable", "error")
    if (
        "unable to obtain query" in lowered
        or "unable to retrieve query" in lowered
    ):
        return True
    return any(
        term in lowered and any(marker in lowered for marker in invalid_markers)
        for term in ("history", "webenv", "query key")
    )


def _is_expired_ncbi_history(error: requests.RequestException) -> bool:
    response = error.response
    status_code = response.status_code if response is not None else None
    body = response.text if response is not None else ""
    message = f"{error} {body}"
    return (
        status_code in {400, 404} and _is_ncbi_history_error(message)
    ) or "history expired" in message.casefold()


def _ncbi_response_evidence(response: Any, retstart: int, retmax: int) -> str:
    headers = getattr(response, "headers", {})
    status_code = getattr(response, "status_code", "unknown")
    content_type = headers.get("Content-Type", "unknown")
    content_length = headers.get("Content-Length", "unknown")
    body = str(getattr(response, "text", ""))[:600]
    return (
        f"HTTP {status_code}, Content-Type={content_type!r}, "
        f"Content-Length={content_length!r}, retstart={retstart}, "
        f"retmax={retmax}, body_prefix={body!r}"
    )


def _ena_reported_total(headers: Any) -> int | None:
    for key in ("X-Total-Count", "X-Total-Records", "X-ENA-Total-Count"):
        value = headers.get(key) if hasattr(headers, "get") else None
        if value is not None:
            try:
                return int(value)
            except (TypeError, ValueError):
                return None
    content_range = headers.get("Content-Range") if hasattr(headers, "get") else None
    if content_range:
        match = re.fullmatch(r"(?:\*|\d+-\d+)/(\d+)", str(content_range))
        if match:
            return int(match.group(1))
    return None


def _ena_response_rows(response: Any) -> Iterator[dict[str, str]]:
    iter_lines = getattr(response, "iter_lines", None)
    if callable(iter_lines):
        response_lines = iter_lines(decode_unicode=True)
        lines = (
            line.decode("utf-8") if isinstance(line, bytes) else line
            for line in response_lines
        )
    else:
        lines = io.StringIO(response.text)
    yield from csv.DictReader(lines, delimiter="\t")


def _annotate_platform(record: dict[str, Any]) -> dict[str, Any]:
    missing_values = {"", "NAN", "NONE", "NA", "N/A", "UNKNOWN", "NOT PROVIDED"}
    values = [
        str(record.get(key, "")).strip()
        for key in ("sequencing_platform", "instrument_platform", "instrument_model")
    ]
    text = " ".join(value for value in values if value.upper() not in missing_values)
    text = text.upper().replace("_", " ")
    family = next(
        (name for name, tokens in _PLATFORM_FAMILIES if any(token in text for token in tokens)),
        "OTHER" if text.strip() else "UNKNOWN",
    )
    technology = (
        "LONG_READ" if family in {"OXFORD_NANOPORE", "PACBIO_SMRT"} else
        "SHORT_READ" if family in {
            "ILLUMINA", "ION_TORRENT", "BGI_MGI", "LS454", "ABI_SOLID"
        } else "UNKNOWN"
    )
    record["platform_family"] = family
    record["sequencing_technology"] = technology
    record["platform_metadata_status"] = (
        "AVAILABLE" if family != "UNKNOWN" else "MISSING"
    )
    return record



def ena_country_clause(terms: list[str]) -> str:
    """ENA query fragment for a list of country spellings. Every name is matched exactly; single-word names also get a
    trailing wildcard. ENA's wildcard silently matches NOTHING for names containing a space ("South Africa*" -> 0 runs while
    "South Africa" -> 80 in the A. baumannii WGS check), so a wildcard-only clause lost every multi-word country."""
    parts: list[str] = []
    for term in dict.fromkeys(str(t).strip() for t in terms if str(t).strip()):
        parts.append(f'country="{term}"')
        if " " not in term:
            parts.append(f'country="{term}*"')
    return "(" + " OR ".join(parts) + ")"


def ena_country_prefilter_enabled(config: dict[str, Any] | None, key: str = "ena_country_prefilter") -> bool:
    """Whether a repository's country field is used as a server-side pre-filter (ENA `country`; NCBI BioSample
    `geo_loc_name` via `search.ncbi_country_prefilter`).

    `search.<key>`: true | false | auto (default).
    * auto = on only for bounded exploratory searches (a sample is wanted, so recall at the margin is acceptable)
      and never when a publication-evidence file can supply locations for records ENA lacks a country for.
    * Exhaustive searches keep the completeness-first behaviour (local geography filtering) unless set to true.
    """
    config = config or {}
    search = config.get("search", {}) or {}
    setting = str(search.get(key, "auto")).strip().lower()
    if setting in {"true", "yes", "1", "on"}:
        return True
    if setting in {"false", "no", "0", "off"}:
        return False
    if (config.get("geography", {}) or {}).get("publication_evidence_file"):
        return False
    mode = str(search.get("discovery_mode", "")).strip().lower()
    if not mode:
        mode = "bounded" if search.get("max_results") is not None else "exhaustive"
    return mode == "bounded"


def _ena_date_clause(config: dict[str, Any]) -> str:
    """Server-side ENA date pre-filter (collection/first_public/last_updated)."""
    filters = config.get("filters", {}) or {}
    field = str((config.get("date_filter", {}) or {}).get("field", "collection")).lower()
    # Only push down when missing dates are excluded; otherwise local filter decides.
    if str((config.get("date_filter", {}) or {}).get("missing", "exclude")).lower() == "include":
        return ""
    ena_field = {
        "collection": "collection_date",
        "release": "first_public",
        "submission": "first_created",
        "update": "last_updated",
    }.get(field)
    start = filters.get(f"{field}_date_from")
    end = filters.get(f"{field}_date_to")
    if not ena_field or not (start or end):
        return ""
    # ENA stores partial collection dates (e.g. "2019") inconsistently, so a
    # server-side collection-date cut could silently drop records the local
    # filter would keep. Push it down only when the user opts in.
    if field == "collection" and not (config.get("date_filter", {}) or {}).get("server_side"):
        return ""
    parts = []
    if start:
        parts.append(f"{ena_field}>={_full_date(start, last=False)}")
    if end:
        parts.append(f"{ena_field}<={_full_date(end, last=True)}")
    return "(" + " AND ".join(parts) + ")"


def _full_date(value: Any, last: bool) -> str:
    """ENA's date queries need YYYY-MM-DD; expand the partial dates the pipeline accepts (2022, 2022-03)."""
    import calendar
    parts = str(value).strip()[:10].split("-")
    year = int(parts[0])
    month = int(parts[1]) if len(parts) > 1 and parts[1] else (12 if last else 1)
    day = int(parts[2]) if len(parts) > 2 and parts[2] else (calendar.monthrange(year, month)[1] if last else 1)
    return f"{year:04d}-{month:02d}-{day:02d}"

class SequenceRepositoryClient:
    def __init__(
        self,
        email: str = "",
        api_key: str = "",
        timeout: int = 60,
        retries: int = 5,
        session: requests.Session | None = None,
        ena_requests_per_second: float = 2.0,
        ncbi_requests_per_second: float | None = None,
    ) -> None:
        if ena_requests_per_second <= 0 or (
            ncbi_requests_per_second is not None
            and ncbi_requests_per_second <= 0
        ):
            raise ValueError("Provider request rates must be positive")
        self.email = email
        self.api_key = api_key
        self.timeout = timeout
        self.retries = retries
        self.ena_requests_per_second = float(ena_requests_per_second)
        self.ncbi_requests_per_second = float(
            ncbi_requests_per_second
            if ncbi_requests_per_second is not None
            else 10.0 if api_key else 3.0
        )
        self.session = session or requests.Session()
        self.session.headers.update({"User-Agent": "PublicWGSDataPipeline/1.0"})
        self._last_ncbi_request = 0.0
        self._last_ena_request = 0.0
        self.ena_page_size = 1000
        self.ncbi_page_size = 500
        self.ncbi_enrichment_batch_size = 20
        self.ena_lookup_batch_size = 200
        self.ncbi_history = "auto"          # true | false | auto (set from search.ncbi_history)
        self._uid_lists: dict[str, list[str]] = {}  # set from search.ena_lookup_batch_size
        self._search_request_counts: dict[str, int] | None = None
        self._last_ena_reported_total: int | None = None

    # ---- Entrez history or the history-free equivalent ---------------------------------------
    def _entrez_search(self, db: str, term: str) -> tuple[int, str, str]:
        """ESearch -> (count, webenv, query_key). With history unavailable (or search.ncbi_history: false) returns a
        UID-list token instead of a WebEnv; `_entrez_fetch` understands both."""
        base = {"email": self.email, "api_key": self.api_key}
        mode = str(self.ncbi_history).lower()
        if mode != "false":
            try:
                root = ET.fromstring(
                    self._get(f"{EUTILS_URL}/esearch.fcgi", dict(base, db=db, term=term, usehistory="y", retmax=0)).text
                )
                count = int(root.findtext("Count", "0"))
                webenv, query_key = root.findtext("WebEnv", ""), root.findtext("QueryKey", "")
                if not count or (webenv and query_key):
                    return count, webenv, query_key
                if mode == "true":
                    raise RuntimeError("NCBI ESearch did not return history identifiers")
                logging.getLogger("WGSDataPipeline").warning(
                    "NCBI returned no history identifiers; using history-free UID paging for db=%s.", db)
            except requests.RequestException as exc:
                if mode == "true":
                    raise
                logging.getLogger("WGSDataPipeline").warning(
                    "NCBI history unavailable (%s); using history-free UID paging for db=%s.", exc, db)
        token = entrez_paging.encode_token(db, term)
        count, uids = entrez_paging.list_uids(
            self._get, f"{EUTILS_URL}/esearch.fcgi", db, term, base_params=base)
        self._uid_lists[token] = uids
        return count, token, "UIDLIST"

    def _entrez_fetch(self, db: str, webenv: str, query_key: str, retstart: int, retmax: int,
                      **extra: Any) -> requests.Response:
        """EFetch one page, by WebEnv/QueryKey or from the history-free UID list."""
        params: dict[str, Any] = dict(extra, db=db, retstart=retstart, retmax=retmax,
                                      email=self.email, api_key=self.api_key)
        if entrez_paging.is_token(webenv):
            uids = self._uid_lists.get(webenv)
            if uids is None:                       # resumed in a new process: rebuild from the token
                tdb, term = entrez_paging.decode_token(webenv)
                _, uids = entrez_paging.list_uids(
                    self._get, f"{EUTILS_URL}/esearch.fcgi", tdb, term,
                    base_params={"email": self.email, "api_key": self.api_key})
                self._uid_lists[webenv] = uids
            params.pop("retstart"); params.pop("retmax")
            params["id"] = ",".join(uids[retstart:retstart + retmax])
        else:
            params.update(query_key=query_key, WebEnv=webenv)
        return self._get(f"{EUTILS_URL}/efetch.fcgi", params)

    def _get(self, url: str, params: dict[str, Any]) -> requests.Response:
        for attempt in range(self.retries):
            try:
                is_ncbi = url.startswith(EUTILS_URL)
                interval = 1 / (
                    self.ncbi_requests_per_second
                    if is_ncbi
                    else self.ena_requests_per_second
                )
                previous_request = (
                    self._last_ncbi_request if is_ncbi else self._last_ena_request
                )
                wait = (
                    interval - (time.monotonic() - previous_request)
                    if previous_request
                    else 0
                )
                if wait > 0:
                    time.sleep(wait)
                clean_params = {
                    key: value
                    for key, value in params.items()
                    if value is not None and value != ""
                }
                if self._search_request_counts is not None:
                    provider = "NCBI" if url.startswith(EUTILS_URL) else "ENA"
                    self._search_request_counts[provider] += 1
                request_options = {
                    "params": clean_params,
                    "timeout": self.timeout,
                }
                if not is_ncbi:
                    request_options["stream"] = True
                use_post = (
                    is_ncbi
                    and sum(len(str(k)) + len(str(v)) for k, v in clean_params.items()) > 1500
                    and hasattr(self.session, "post")
                )
                if use_post:
                    response = self.session.post(
                        url, data=clean_params, timeout=self.timeout
                    )
                else:
                    response = self.session.get(url, **request_options)
                if is_ncbi:
                    self._last_ncbi_request = time.monotonic()
                else:
                    self._last_ena_request = time.monotonic()
                response.raise_for_status()
                return response
            except requests.RequestException as exc:
                close = getattr(exc.response, "close", None)
                if callable(close):
                    close()
                status_code = exc.response.status_code if exc.response is not None else None
                if (
                    status_code is not None
                    and 400 <= status_code < 500
                    and status_code not in {408, 429}
                ):
                    raise
                if attempt + 1 == self.retries:
                    raise
                retry_after = 0.0
                if exc.response is not None:
                    try:
                        retry_after = float(exc.response.headers.get("Retry-After", 0))
                    except (TypeError, ValueError):
                        retry_after = 0.0
                time.sleep(max(retry_after, min(2**attempt, 30)))
        raise RuntimeError("Request retry loop ended unexpectedly")

    def resolve_taxids(self, names: list[str]) -> dict[str, int]:
        resolved: dict[str, int] = {}
        for name in names:
            response = self._get(
                f"{EUTILS_URL}/esearch.fcgi",
                {
                    "db": "taxonomy",
                    "term": f'"{name}"[All Names]',
                    "retmode": "xml",
                    "retmax": 10,
                    "email": self.email,
                    "api_key": self.api_key,
                },
            )
            root = ET.fromstring(response.text)
            ids = [node.text for node in root.findall(".//IdList/Id") if node.text]
            if not ids:
                raise ValueError(f"NCBI Taxonomy did not resolve organism: {name}")
            summary = self._get(
                f"{EUTILS_URL}/esummary.fcgi",
                {
                    "db": "taxonomy",
                    "id": ",".join(ids),
                    "retmode": "json",
                    "email": self.email,
                    "api_key": self.api_key,
                },
            ).json()
            results = summary.get("result", {})
            normalized_name = " ".join(name.casefold().split())
            exact = [
                int(taxid)
                for taxid in ids
                if " ".join(
                    str(results.get(str(taxid), {}).get("scientificname", "")).casefold().split()
                )
                == normalized_name
            ]
            resolved[name] = int(exact[0] if exact else ids[0])
        return resolved

    def search_ena(
        self,
        taxids: list[int],
        all_organisms: bool,
        strategy: str | None,
        max_results: int | None,
        config: dict[str, Any] | None = None,
        database=None,
        search_id: str | None = None,
        resume: bool = False,
    ) -> list[dict[str, Any]]:
        if not taxids and not all_organisms:
            raise ValueError("Specify organism names/TaxIDs or explicitly enable all_organisms")

        taxa_query = " OR ".join(f"tax_tree({taxid})" for taxid in taxids)
        conditions = [f"({taxa_query})"] if taxa_query else ["run_accession IS NOT NULL"]
        if strategy:
            conditions.append(f'library_strategy="{strategy}"')
        search_settings = (config or {}).get("search", {})
        layout = str(search_settings.get("library_layout", "ANY")).upper()
        if layout in {"PAIRED", "SINGLE"}:
            conditions.append(f'library_layout="{layout}"')
        for field in ("library_source", "library_selection"):
            value = str(search_settings.get(field, "")).strip()
            if value:
                conditions.append(f'{field}="{value}"')
        instrument_platforms = [
            str(p).strip().upper()
            for p in search_settings.get("instrument_platforms", [])
            if str(p).strip()
        ]
        if instrument_platforms:
            conditions.append(
                "("
                + " OR ".join(
                    f'instrument_platform="{platform}"'
                    for platform in instrument_platforms
                )
                + ")"
            )
        # Geography: ENA's `country` field is used ONLY as a recall-oriented
        # server-side pre-filter (wildcards, aliases) so that continent-wide /
        # all-pathogen searches do not stream every run in the archive.
        # Authoritative sample-origin filtering is still applied locally
        # after metadata enrichment.
        selected = resolve_geography_selection((config or {}).get("geography", {}))
        if selected and ena_country_prefilter_enabled(config):
            terms = ena_country_terms(selected)
            if terms:
                conditions.append(ena_country_clause(terms))
        date_clause = _ena_date_clause(config or {})
        if date_clause:
            conditions.append(date_clause)
        query = " AND ".join(conditions)

        rows: list[dict[str, Any]] = []
        checkpoint = (
            database.get_discovery_search(search_id)["providers"].get("ENA", {})
            if database is not None and search_id and resume
            else {}
        )
        self._last_ena_reported_total = (
            checkpoint.get("search_params", {}).get("provider_reported_total")
        )
        if checkpoint.get("status") in {"COMPLETE", "INCOMPLETE_LIMIT_REACHED"}:
            self._last_ena_pages_requested = 0
            self._last_ena_records_retrieved = checkpoint.get("records_retrieved", 0)
            self._last_ena_limit_reached = checkpoint.get("status") == "INCOMPLETE_LIMIT_REACHED"
            self._last_ena_reported_total = checkpoint.get(
                "search_params", {}
            ).get("provider_reported_total")
            return []
        chunk_size = max(1, int(self.ena_page_size))
        api_limit = (
            0
            if max_results is None or max_results > 100_000
            else max_results
        )
        records_seen = 0
        pages_requested = 0
        page_number = 0
        limit_reached = False
        if database is not None and search_id:
            database.update_discovery_provider_checkpoint(
                search_id,
                "ENA",
                {
                    "query": query,
                    "fields": ENA_FIELDS,
                    "provider_reported_total": self._last_ena_reported_total,
                    "resume_strategy": "restart_query_and_skip_enriched_records",
                },
                {"record_offset": 0, "resume_strategy": "restart_query"},
            )

        def persist_chunk(page: list[dict[str, str]]) -> None:
            nonlocal page_number
            normalized = [self._standardize_ena(row) for row in page]
            if database is not None and search_id:
                existing = database.get_discovery_records_for_accessions(
                    search_id,
                    "ENA",
                    [str(record.get("run_accession", "")) for record in normalized],
                )
                missing = [
                    record
                    for record in normalized
                    if str(record.get("run_accession", "")) not in existing
                    or existing[str(record.get("run_accession", ""))].get("metadata_status")
                    == "METADATA_RETRIEVAL_FAILED"
                ]
                enriched_missing = (
                    self.enrich_ena_records(missing) if missing else []
                )
                enriched_by_accession = {
                    str(record.get("run_accession", "")): record
                    for record in enriched_missing
                }
                enriched = [
                    existing.get(
                        str(record.get("run_accession", "")),
                        enriched_by_accession.get(
                            str(record.get("run_accession", "")), record
                        ),
                    )
                    for record in normalized
                ]
                database.save_discovery_page(
                    search_id,
                    "ENA",
                    enriched,
                    {
                        "query": query,
                        "provider_reported_total": self._last_ena_reported_total,
                        "resume_strategy": "restart_query_and_skip_enriched_records",
                    },
                    {
                        "record_offset": records_seen,
                        "resume_strategy": "restart_query",
                    },
                    page_number,
                )
            else:
                rows.extend(self.enrich_ena_records(normalized))
            page_number += 1

        response = None
        try:
            response = self._get(
                f"{ENA_URL}/search",
                {
                    "result": "read_run",
                    "query": query,
                    "fields": ENA_FIELDS,
                    "format": "tsv",
                    "limit": api_limit,
                },
            )
            pages_requested = 1
            response_total = _ena_reported_total(
                getattr(response, "headers", {})
            )
            if response_total is not None:
                self._last_ena_reported_total = response_total
            chunk: list[dict[str, str]] = []
            for record in _ena_response_rows(response):
                if max_results is not None and records_seen >= max_results:
                    limit_reached = (
                        self._last_ena_reported_total is None
                        or self._last_ena_reported_total > records_seen
                    )
                    break
                chunk.append(record)
                records_seen += 1
                if len(chunk) >= chunk_size:
                    persist_chunk(chunk)
                    chunk = []
            else:
                limit_reached = (
                    max_results is not None
                    and records_seen >= max_results
                    and (
                        self._last_ena_reported_total is None
                        or self._last_ena_reported_total > records_seen
                    )
                )
            if chunk:
                persist_chunk(chunk)
        except Exception as exc:
            if database is not None and search_id:
                database.set_discovery_provider_status(
                    search_id,
                    "ENA",
                    "INCOMPLETE"
                    if isinstance(exc, ProviderResponseIncomplete)
                    else "INTERRUPTED",
                    str(exc),
                )
            raise
        finally:
            close = getattr(response, "close", None)
            if callable(close):
                close()
        self._last_ena_pages_requested = pages_requested
        self._last_ena_limit_reached = limit_reached
        if database is not None and search_id:
            provider_checkpoint = database.get_discovery_search(search_id)[
                "providers"
            ]["ENA"]
            self._last_ena_records_retrieved = provider_checkpoint[
                "records_retrieved"
            ]
            final_status = (
                "INCOMPLETE_LIMIT_REACHED"
                if self._last_ena_limit_reached
                else "COMPLETE"
            )
            database.set_discovery_provider_status(search_id, "ENA", final_status)
            return []
        self._last_ena_records_retrieved = records_seen
        return rows

    def _ena_lookup(
        self,
        result: str,
        accession_field: str,
        accessions: list[str],
        fields: str,
        batch_size: int = 200,
    ) -> list[dict[str, str]]:
        rows: list[dict[str, str]] = []
        valid_accessions = [
            accession
            for accession in dict.fromkeys(accessions)
            if accession and all(
                character.isalnum() or character in "._-" for character in accession
            )
        ]
        def fetch_batch(batch: list[str]) -> list[dict[str, str]]:
            values = ",".join(f'"{accession}"' for accession in batch)
            try:
                response = self._get(
                    f"{ENA_URL}/search",
                    {
                        "result": result,
                        "query": f"{accession_field} IN ({values})",
                        "fields": fields,
                        "format": "tsv",
                        "limit": 1000,
                    },
                )
            except requests.HTTPError as exc:
                status_code = exc.response.status_code if exc.response is not None else None
                if status_code != 400:
                    raise
                if len(batch) > 1:
                    midpoint = len(batch) // 2
                    logging.getLogger("WGSDataPipeline").warning(
                        "ENA %s lookup returned HTTP 400 for batch of %d accessions; splitting.",
                        result,
                        len(batch),
                    )
                    return fetch_batch(batch[:midpoint]) + fetch_batch(batch[midpoint:])
                logging.getLogger("WGSDataPipeline").warning(
                    "ENA %s lookup failed for %s: HTTP 400",
                    result,
                    batch[0],
                )
                return []
            return list(csv.DictReader(io.StringIO(response.text), delimiter="\t"))

        for offset in range(0, len(valid_accessions), batch_size):
            batch = valid_accessions[offset : offset + batch_size]
            rows.extend(fetch_batch(batch))
        return rows

    def lookup_runs(self, source: str, accessions: list[str], batch_size: int = 40) -> dict[str, Any]:
        """Look up specific run accessions in one repository ("ENA" or "NCBI") without any taxon/country filter.

        Returns {"rows": standardized rows, "failed": {accession: error}}. A batch that cannot be retrieved is reported in
        ``failed`` (so the caller can say "could not check"); it is never reported as "not found". Rows come back only for
        the accessions that were asked for - other runs of the same BioSample are not pulled in."""
        wanted = [a for a in dict.fromkeys(str(x).strip() for x in accessions) if a]
        rows: list[dict[str, Any]] = []
        failed: dict[str, str] = {}
        size = max(1, int(batch_size))
        for offset in range(0, len(wanted), size):
            batch = wanted[offset:offset + size]
            try:
                if source.upper() == "ENA":
                    found = [self._standardize_ena(r) for r in self._ena_lookup(
                        "read_run", "run_accession", batch, ENA_FIELDS, size)]
                    found = self.enrich_ena_records(found, size)
                elif source.upper() == "NCBI":
                    found = self._lookup_ncbi_runs(batch)
                else:
                    raise ValueError(f"unknown lookup source {source}")
            except Exception as exc:  # noqa: BLE001 - recorded per accession, never turned into "not found"
                for accession in batch:
                    failed[accession] = f"{type(exc).__name__}: {exc}"[:300]
                continue
            keep = set(batch)
            rows.extend(r for r in found if str(r.get("run_accession", "")).strip() in keep)
        return {"rows": rows, "failed": failed}

    def _ena_count(self, field: str, accession: str) -> int | None:
        """Total runs ENA reports for one project/sample (portal `count` endpoint); None when it cannot be obtained."""
        try:
            response = self._get(f"{ENA_URL}/count", {"result": "read_run", "query": f'{field}="{accession}"'})
            return int(str(response.text).strip().splitlines()[-1])
        except Exception:  # noqa: BLE001
            return None

    def expand_runs(self, source: str, kind: str, accessions: list[str], max_runs: int = 2000,
                    batch_size: int = 20) -> dict[str, Any]:
        """All runs of the given BioProjects (kind='bioproject') or BioSamples (kind='biosample') in one repository.

        Returns {"rows", "failed": {accession: error}, "stats": {accession: {...}}, "truncated": {accession: stats}}.
        ``stats`` per accession: reported_total (what the repository says exist; None = unknown), retrieved (rows received),
        retained (rows kept: at most ``max_runs``), excluded_by_cap, pagination_complete. A project or sample over the cap
        is cut and listed in ``truncated`` - the caller must never present the result as exhaustive."""
        wanted = [a for a in dict.fromkeys(str(x).strip() for x in accessions) if a and all(c.isalnum() or c in "._-" for c in a)]
        size = 1 if kind == "bioproject" else max(1, int(batch_size))
        rows: list[dict[str, Any]] = []
        failed: dict[str, str] = {}
        stats: dict[str, dict[str, Any]] = {}
        field = "study_accession" if kind == "bioproject" else "sample_accession"
        tag = "BioProject" if kind == "bioproject" else "BioSample"

        def fetch(batch: list[str], cap: int) -> tuple[list[dict[str, Any]], bool, int | None]:
            """rows (at most cap+1 for ENA), over-cap flag, repository-reported total when it is known"""
            if source.upper() == "ENA":
                values = ",".join(f'"{a}"' for a in batch)
                response = self._get(f"{ENA_URL}/search", {
                    "result": "read_run", "query": f"{field} IN ({values})", "fields": ENA_FIELDS,
                    "format": "tsv", "limit": cap + 1})
                found = list(csv.DictReader(io.StringIO(response.text), delimiter="\t"))
                over = len(found) > cap
                total = len(found) if not over else (self._ena_count(field, batch[0]) if len(batch) == 1 else None)
                found = [self._standardize_ena(r) for r in found[:cap]]
                return (self.enrich_ena_records(found, size) if found else found), over, total
            if source.upper() == "NCBI":
                count, webenv, query_key = self._entrez_search("sra", " OR ".join(f"{a}[{tag}]" for a in batch))
                found = []
                if count:
                    response = self._entrez_fetch("sra", webenv, query_key, 0, min(count, cap),
                                                  rettype="runinfo", retmode="text")
                    reader = csv.DictReader(io.StringIO(getattr(response, "text", "")))
                    if "Run" not in (reader.fieldnames or []):
                        raise RuntimeError("NCBI run info response has no Run column")
                    found = self.enrich_ncbi_records(
                        [self._standardize_ncbi(r) for r in reader if str(r.get("Run", "")).strip()])
                return found, count > cap, int(count)
            raise ValueError(f"unknown source {source}")

        def run_batch(batch: list[str]) -> None:
            cap = max_runs * len(batch)
            try:
                found, over, total = fetch(batch, cap)
            except Exception as exc:  # noqa: BLE001 - recorded per accession, never turned into "no runs"
                for accession in batch:
                    failed[accession] = f"{type(exc).__name__}: {exc}"[:300]
                return
            if over and len(batch) > 1:                       # find out WHICH sample is responsible
                for accession in batch:
                    run_batch([accession])
                return
            rows.extend(found)
            if len(batch) == 1:
                kept = min(len(found), max_runs)
                retrieved = len(found) + (1 if over and source.upper() == "ENA" else 0)
                stats[batch[0]] = {
                    "reported_total": total, "retrieved": retrieved, "retained": kept,
                    "excluded_by_cap": (max(0, total - kept) if total is not None else (None if over else 0)),
                    "pagination_complete": not over}
                return
            owner = "biosample_accession"
            for accession in batch:
                n = sum(1 for r in found if r.get(owner) == accession)
                stats[accession] = {"reported_total": n, "retrieved": n, "retained": n, "excluded_by_cap": 0,
                                    "pagination_complete": True}

        for offset in range(0, len(wanted), size):
            run_batch(wanted[offset:offset + size])
        truncated = {a: st for a, st in stats.items() if not st["pagination_complete"]}
        return {"rows": rows, "failed": failed, "stats": stats, "truncated": truncated}

    def _lookup_ncbi_runs(self, batch: list[str]) -> list[dict[str, Any]]:
        term = " OR ".join(f"{accession}[Accession]" for accession in batch)
        count, webenv, query_key = self._entrez_search("sra", term)
        if not count:
            return []
        response = self._entrez_fetch("sra", webenv, query_key, 0, max(count, len(batch)),
                                      rettype="runinfo", retmode="text")
        reader = csv.DictReader(io.StringIO(getattr(response, "text", "")))
        rows = [r for r in reader if str(r.get("Run", "")).strip()]
        if "Run" not in (reader.fieldnames or []):
            raise RuntimeError("NCBI run info response has no Run column")
        standardized = [self._standardize_ncbi(r) for r in rows]
        return self.enrich_ncbi_records(standardized)

    def enrich_ena_records(
        self, records: list[dict[str, Any]], batch_size: int | None = None
    ) -> list[dict[str, Any]]:
        """Batch-retrieve sample and project metadata for ENA run records."""
        if not records:
            return records
        batch_size = int(batch_size or self.ena_lookup_batch_size)
        samples = self._ena_lookup(
            "sample",
            "sample_accession",
            [
                str(record.get("sample_accession", ""))
                for record in records
            ],
            ",".join(
                (
                    "sample_accession",
                    "secondary_sample_accession",
                    "tax_id",
                    "scientific_name",
                    "strain",
                    "sub_strain",
                    "isolate",
                    "host",
                    "host_scientific_name",
                    "isolation_source",
                    "country",
                    "collection_date",
                    "sample_title",
                    "tax_lineage",
                )
            ),
            batch_size,
        )
        sample_by_accession = {}
        for sample in samples:
            for accession_field in ("sample_accession", "secondary_sample_accession"):
                accession = str(sample.get(accession_field, "")).strip()
                if accession:
                    sample_by_accession[accession] = sample

        studies = self._ena_lookup(
            "study",
            "study_accession",
            [
                str(record.get("study_accession", ""))
                for record in records
            ],
            "study_accession,secondary_study_accession,study_title,study_description,first_public",
            batch_size,
        )
        study_by_accession = {}
        for study in studies:
            for accession_field in ("study_accession", "secondary_study_accession"):
                accession = str(study.get(accession_field, "")).strip()
                if accession:
                    study_by_accession[accession] = study

        sample_aliases = {
            "sample_accession": "biosample_accession",
            "tax_id": "taxid",
            "scientific_name": "organism",
            "country": "collection_country",
        }
        for record in records:
            sample = sample_by_accession.get(
                str(record.get("sample_accession", "")).strip()
            )
            if sample:
                record["raw_ena_sample_metadata"] = dict(sample)
                for source_field, value in sample.items():
                    target_field = sample_aliases.get(source_field, source_field)
                    if value and not record.get(target_field):
                        record[target_field] = value
            study = study_by_accession.get(
                str(record.get("study_accession", "")).strip()
            )
            if study:
                record["raw_ena_study_metadata"] = dict(study)
                for field in ("study_title", "study_description"):
                    if study.get(field) and not record.get(field):
                        record[field] = study[field]
            record["metadata_status"] = "METADATA_RETRIEVED"
        return records

    @staticmethod
    def _standardize_ena(row: dict[str, Any]) -> dict[str, Any]:
        result = dict(row)
        try:
            reads = float(row.get("read_count", ""))
            bases = float(row.get("base_count", ""))
            per_spot = bases / reads if reads else 0
            reads_per_spot = 2 if "PAIR" in str(row.get("library_layout", "")).upper() else 1
            read_length = str(per_spot / reads_per_spot) if reads else ""
            spot_length = str(per_spot) if reads else ""
        except (TypeError, ValueError):
            read_length = ""
            spot_length = ""
        collection_date = row.get("collection_date", "")
        if not collection_date and row.get("collection_date_start"):
            start = str(row["collection_date_start"]).strip()
            end = str(row.get("collection_date_end", "")).strip()
            collection_date = f"{start}/{end}" if end and end != start else start
        result.update(
            {
                "run_accession": row.get("run_accession", ""),
                "biosample_accession": row.get("sample_accession", ""),
                "bioproject_accession": row.get("study_accession", ""),
                "taxid": row.get("tax_id", ""),
                "organism": row.get("scientific_name", ""),
                "sequencing_platform": row.get("instrument_platform", ""),
                "read_count": row.get("read_count", ""),
                "base_count": row.get("base_count", ""),
                "avg_read_length": read_length,
                "avg_length_per_spot": spot_length,
                "size_bytes": row.get("fastq_bytes", ""),
                "collection_date": collection_date,
                "release_date": row.get("first_public", ""),
                "last_update_date": row.get("last_updated", ""),
                "collection_country": row.get("geo_loc_name") or row.get("country", ""),
                "lat_lon": ", ".join(
                    value for value in (row.get("lat", ""), row.get("lon", "")) if value
                ),
                "source_database": "ENA",
                "raw_ena_metadata": dict(row),
            }
        )
        return _annotate_platform(result)

    @staticmethod
    def _build_ncbi_sra_query(
        taxids: list[int],
        all_organisms: bool,
        strategy: str | None,
        config: dict[str, Any] | None = None,
    ) -> str:
        if not taxids and not all_organisms:
            raise ValueError("Specify organism names/TaxIDs or explicitly enable all_organisms")
        query = " OR ".join(f"txid{taxid}[Organism:exp]" for taxid in taxids)
        if not query:
            query = "all[sb]"
        if strategy:
            query += f' AND "{strategy}"[Strategy]'
        search_settings = (config or {}).get("search", {})
        layout = str(search_settings.get("library_layout", "ANY")).upper()
        if layout in {"PAIRED", "SINGLE"}:
            query += f' AND "{layout}"[Layout]'
        source = str(search_settings.get("library_source", "")).strip()
        if source:
            query += f' AND "{source}"[Source]'
        selection = str(search_settings.get("library_selection", "")).strip()
        if selection:
            query += f' AND "{selection}"[Selection]'
        instrument_platforms = [
            str(p).strip().upper()
            for p in search_settings.get("instrument_platforms", [])
            if str(p).strip()
        ]
        if instrument_platforms:
            platform_clause = " OR ".join(
                f'"{platform}"[Platform]' for platform in instrument_platforms
            )
            query += f" AND ({platform_clause})"
        return query

    def search_ncbi(
        self,
        taxids: list[int],
        all_organisms: bool,
        strategy: str | None,
        max_results: int | None,
        database=None,
        search_id: str | None = None,
        resume: bool = False,
        config: dict[str, Any] | None = None,
    ) -> list[dict[str, Any]]:
        if not taxids and not all_organisms:
            raise ValueError("Specify organism names/TaxIDs or explicitly enable all_organisms")

        search_settings = (config or {}).get("search", {})
        geography = (config or {}).get("geography", {})
        route = str(search_settings.get("ncbi_discovery_route", "auto")).strip().lower()
        if route not in {"auto", "sra", "biosample_first"}:
            raise ValueError("search.ncbi_discovery_route must be auto, sra, or biosample_first")
        has_geography = bool(resolve_geography_selection(geography))
        if route == "biosample_first" or (route == "auto" and has_geography):
            return self._search_ncbi_biosample_first(
                taxids=taxids,
                all_organisms=all_organisms,
                strategy=strategy,
                max_results=max_results,
                config=config or {},
                database=database,
                search_id=search_id,
                resume=resume,
            )

        query = self._build_ncbi_sra_query(taxids, all_organisms, strategy, config)

        checkpoint = (
            database.get_discovery_search(search_id)["providers"].get("NCBI", {})
            if database is not None and search_id and resume
            else {}
        )
        if checkpoint.get("status") in {"COMPLETE", "INCOMPLETE_LIMIT_REACHED"}:
            self._last_ncbi_pages_requested = 0
            self._last_ncbi_records_retrieved = checkpoint.get("records_retrieved", 0)
            self._last_ncbi_total_count = int(
                checkpoint.get("search_params", {}).get("count", 0)
            )
            self._last_ncbi_limit_reached = checkpoint.get("status") == "INCOMPLETE_LIMIT_REACHED"
            return []

        prior_cursor = checkpoint.get("cursor", {})
        prior_params = checkpoint.get("search_params", {})

        # Older checkpoints may have been created after the database's
        # startup migration. Attach their existing generic history lazily.
        if (
            database is not None
            and search_id
            and resume
            and not checkpoint.get("active_attempt_id")
            and (
                prior_params
                or int(checkpoint.get("last_successful_page", -1)) >= 0
                or int(checkpoint.get("records_processed", 0)) > 0
            )
        ):
            database.ensure_active_discovery_attempt(search_id, "NCBI")
            checkpoint = database.get_discovery_search(search_id)["providers"].get(
                "NCBI", {}
            )
            prior_cursor = checkpoint.get("cursor", {})
            prior_params = checkpoint.get("search_params", {})

        offset = int(prior_cursor.get("retstart", 0))
        prior_count = int(checkpoint.get("records_retrieved", 0))
        next_page_number = int(checkpoint.get("last_successful_page", -1)) + 1
        attempt_id = checkpoint.get("active_attempt_id")

        if database is not None and search_id and resume and attempt_id:
            last_nonempty_page = (
                database.get_last_nonempty_discovery_attempt_page(attempt_id)
            )
            if (
                last_nonempty_page is not None
                and last_nonempty_page["page_number"]
                < checkpoint.get("last_successful_page", -1)
            ):
                safe_offset = int(
                    last_nonempty_page["cursor"].get("retstart", 0)
                )
                if safe_offset < offset:
                    logging.getLogger("WGSDataPipeline").warning(
                        "Rewinding NCBI resume offset from %d to %d because "
                        "later checkpoint pages contained no valid run records.",
                        offset,
                        safe_offset,
                    )
                    offset = safe_offset
                    next_page_number = last_nonempty_page["page_number"] + 1

        def esearch() -> tuple[int, str, str]:
            return self._entrez_search("sra", query)

        if prior_params.get("web_env") and prior_params.get("query_key"):
            count = int(prior_params.get("count", 0))
            webenv = str(prior_params["web_env"])
            query_key = str(prior_params["query_key"])
        else:
            count, webenv, query_key = esearch()
        if count and (not webenv or not query_key):
            raise RuntimeError("NCBI ESearch did not return history identifiers")
        if database is not None and search_id:
            initial_params = {
                "query": query,
                "count": count,
                "web_env": webenv,
                "query_key": query_key,
                "effective_page_size": max(
                    1,
                    int(
                        prior_params.get(
                            "effective_page_size", self.ncbi_page_size
                        )
                    ),
                ),
            }
            if not attempt_id:
                attempt_id = database.start_discovery_attempt(
                    search_id, "NCBI", initial_params
                )
                offset = 0
                prior_count = 0
                next_page_number = 0
            else:
                database.update_discovery_provider_checkpoint(
                    search_id,
                    "NCBI",
                    initial_params,
                    {"retstart": offset},
                )

        batch_size = max(
            1, int(prior_params.get("effective_page_size", self.ncbi_page_size))
        )
        total = min(count, max_results) if max_results is not None else count
        pages_requested = 0
        rows: list[dict[str, Any]] = []
        history_replay_used = False

        def request_runinfo(retstart: int, retmax: int) -> requests.Response:
            return self._entrez_fetch("sra", webenv, query_key, retstart, retmax,
                                      rettype="runinfo", retmode="text")

        def refresh_expired_history(trigger_offset: int) -> None:
            nonlocal count, webenv, query_key, total, offset
            nonlocal history_replay_used, attempt_id, next_page_number, prior_count
            previous_total = count
            count, webenv, query_key = esearch()
            total = min(count, max_results) if max_results is not None else count
            if count and (not webenv or not query_key):
                raise RuntimeError(
                    "NCBI ESearch did not return history identifiers"
                )
            offset = 0
            next_page_number = 0
            prior_count = 0
            history_replay_used = True
            refreshed_params = {
                "query": query,
                "count": count,
                "web_env": webenv,
                "query_key": query_key,
                "effective_page_size": batch_size,
            }
            if previous_total != count:
                refreshed_params["previous_reported_total"] = previous_total
            if database is not None and search_id:
                attempt_id = database.start_discovery_attempt(
                    search_id, "NCBI", refreshed_params
                )
            logging.getLogger("WGSDataPipeline").warning(
                "NCBI history expired at retstart=%d; refreshed history and "
                "restarting from retstart=0 to avoid reusing an offset against "
                "a potentially changed result order (previous total=%d, "
                "refreshed total=%d).",
                trigger_offset,
                previous_total,
                count,
            )

        def uid_mode() -> bool:
            # History-free paging: one UID = one SRA experiment, which can hold several runs (or none).
            return entrez_paging.is_token(webenv)

        while offset < total:
            runinfo_rows: list[dict[str, str]] = []
            while True:
                requested_size = min(batch_size, total - offset)
                retry_with_fresh_history = False
                retry_with_larger_page = False
                page_complete = False
                for page_attempt in range(self.retries):
                    try:
                        response = request_runinfo(offset, requested_size)
                    except requests.RequestException as exc:
                        if (
                            not (database is not None and search_id and resume)
                            or history_replay_used
                            or not _is_expired_ncbi_history(exc)
                        ):
                            raise
                        refresh_expired_history(offset)
                        retry_with_fresh_history = True
                        break
                    pages_requested += 1
                    reader = csv.DictReader(
                        io.StringIO(getattr(response, "text", ""))
                    )
                    invalid_reason = ""
                    try:
                        runinfo_rows = list(reader)
                    except csv.Error as exc:
                        runinfo_rows = []
                        invalid_reason = f"malformed CSV: {exc}"
                    if not invalid_reason and "Run" not in (reader.fieldnames or []):
                        invalid_reason = "the Run column is missing"
                    elif not invalid_reason and not runinfo_rows and not uid_mode():
                        invalid_reason = "the response contains no run rows"
                    elif not invalid_reason and any(
                        not str(row.get("Run", "")).strip()
                        for row in runinfo_rows
                    ):
                        invalid_reason = "one or more rows have no Run accession"
                    if invalid_reason:
                        raw_response = getattr(response, "text", "")
                        if (
                            resume
                            and database is not None
                            and search_id
                            and not history_replay_used
                            and _is_ncbi_history_error(raw_response)
                        ):
                            refresh_expired_history(offset)
                            retry_with_fresh_history = True
                            break
                        max_page_size = min(self.ncbi_page_size, total - offset)
                        if (
                            invalid_reason == "the response contains no run rows"
                            and requested_size < max_page_size
                        ):
                            batch_size = min(
                                max_page_size,
                                max(requested_size + 1, requested_size * 2),
                            )
                            if database is not None and search_id:
                                database.update_discovery_provider_checkpoint(
                                    search_id,
                                    "NCBI",
                                    {
                                        "query": query,
                                        "count": count,
                                        "web_env": webenv,
                                        "query_key": query_key,
                                        "effective_page_size": batch_size,
                                    },
                                    {"retstart": offset},
                                )
                            logging.getLogger("WGSDataPipeline").warning(
                                "NCBI returned an empty RunInfo page at "
                                "retstart=%d with retmax=%d; retrying the same "
                                "offset with retmax=%d. %s",
                                offset,
                                requested_size,
                                batch_size,
                                _ncbi_response_evidence(
                                    response, offset, requested_size
                                ),
                            )
                            retry_with_larger_page = True
                            break
                        if page_attempt + 1 < self.retries:
                            time.sleep(min(2**page_attempt, 30))
                            continue
                        evidence = _ncbi_response_evidence(
                            response, offset, requested_size
                        )
                        logging.getLogger("WGSDataPipeline").error(
                            "NCBI RunInfo response is invalid (%s); %s",
                            invalid_reason,
                            evidence,
                        )
                        raise ProviderResponseIncomplete(
                            f"NCBI RunInfo response at retstart={offset} is "
                            f"invalid: {invalid_reason}; {evidence}"
                        )
                    if not uid_mode() and len(runinfo_rows) > total - offset:
                        raise ProviderResponseIncomplete(
                            f"NCBI returned {len(runinfo_rows)} records at "
                            f"retstart={offset}, exceeding the {total - offset} "
                            "records remaining in the reported result set"
                        )
                    if not uid_mode() and len(runinfo_rows) < requested_size:
                        logging.getLogger("WGSDataPipeline").warning(
                            "NCBI RunInfo returned a short nonempty page (%d of "
                            "%d); committing the returned rows and advancing by "
                            "their count. %s",
                            len(runinfo_rows),
                            requested_size,
                            _ncbi_response_evidence(
                                response, offset, requested_size
                            ),
                        )
                    page_complete = True
                    break
                if retry_with_fresh_history:
                    continue
                if retry_with_larger_page:
                    continue
                if page_complete:
                    break
                raise ProviderResponseIncomplete(
                    f"NCBI RunInfo page at retstart={offset} did not complete"
                )
            if offset >= total:
                break
            if uid_mode():
                runinfo_rows = [r for r in runinfo_rows if str(r.get("Run", "")).strip()]
            standardized = [
                self._standardize_ncbi(row)
                for row in runinfo_rows
            ]
            enriched = standardized
            if database is not None and search_id and resume:
                cached = database.get_discovery_records_for_accessions(
                    search_id,
                    "NCBI",
                    [
                        str(record.get("run_accession", ""))
                        for record in standardized
                    ],
                )
                needs_enrichment = [
                    record
                    for record in standardized
                    if record["run_accession"] not in cached
                    or cached[record["run_accession"]].get("metadata_status")
                    == "METADATA_RETRIEVAL_FAILED"
                ]
                newly_enriched = self.enrich_ncbi_records(
                    needs_enrichment,
                    batch_size=self.ncbi_enrichment_batch_size,
                )
                by_accession = {
                    record["run_accession"]: record
                    for record in newly_enriched
                }
                enriched = [
                    cached.get(record["run_accession"])
                    if record["run_accession"] in cached
                    and record["run_accession"] not in by_accession
                    else by_accession.get(record["run_accession"], record)
                    for record in standardized
                ]
            else:
                enriched = self.enrich_ncbi_records(
                    standardized,
                    batch_size=self.ncbi_enrichment_batch_size,
                )
            next_offset = offset + (requested_size if uid_mode() else len(standardized))
            if database is not None and search_id:
                if not attempt_id:
                    raise RuntimeError(
                        "NCBI page cannot be committed without an active attempt"
                    )
                page_params = {
                    "query": query,
                    "count": count,
                    "web_env": webenv,
                    "query_key": query_key,
                    "effective_page_size": batch_size,
                }
                database.save_ncbi_discovery_attempt_page(
                    search_id,
                    attempt_id,
                    enriched,
                    page_params,
                    {"retstart": next_offset},
                    next_page_number,
                )
                next_page_number += 1
            else:
                rows.extend(enriched)
            offset = next_offset
        self._last_ncbi_pages_requested = pages_requested
        if database is not None and search_id:
            active_counts = database.get_active_attempt_counts(
                search_id, "NCBI"
            )
            self._last_ncbi_records_retrieved = active_counts[
                "records_retrieved"
            ]
        else:
            self._last_ncbi_records_retrieved = prior_count + len(rows)
        self._last_ncbi_total_count = count
        self._last_ncbi_limit_reached = (
            max_results is not None and count > max_results
        )
        if database is not None and search_id:
            active_counts = database.get_active_attempt_counts(
                search_id, "NCBI"
            )
            actual_total = int(active_counts["records_processed"])
        else:
            actual_total = len(
                {
                    str(record.get("run_accession", "")).strip()
                    for record in rows
                    if str(record.get("run_accession", "")).strip()
                }
            )
        if uid_mode():
            logging.getLogger("WGSDataPipeline").info(
                "NCBI history-free paging: %d SRA experiments -> %d unique runs.", total, actual_total)
        elif actual_total != total:
            raise ProviderResponseIncomplete(
                f"NCBI returned {actual_total} unique run accessions for "
                f"a requested total of {total}; refusing to mark the "
                "provider complete"
            )
        if database is not None and search_id:
            final_status = (
                "INCOMPLETE_LIMIT_REACHED"
                if self._last_ncbi_limit_reached
                else "COMPLETE"
            )
            database.set_discovery_provider_status(search_id, "NCBI", final_status)
            return []
        return rows

    @staticmethod
    def _build_ncbi_biosample_query(
        taxids: list[int],
        all_organisms: bool,
        config: dict[str, Any] | None = None,
    ) -> tuple[str, set[str]]:
        if not taxids and not all_organisms:
            raise ValueError("Specify organism names/TaxIDs or explicitly enable all_organisms")
        org_clause = " OR ".join(f"txid{taxid}[Organism:exp]" for taxid in taxids)
        if not org_clause:
            org_clause = "all[sb]"
        geography = (config or {}).get("geography", {})
        selected_countries = resolve_geography_selection(geography) or []
        target_countries = {
            normalize_country_name(str(country))
            for country in selected_countries
            if str(country).strip()
        }
        # NCBI [All Fields] country searches can match sequencing centres,
        # submitters, and institutions. Retrieve organism candidates first;
        # sample-origin geography is applied after BioSample/SRA metadata is linked.
        # Optional recall-oriented pre-filter on the BioSample geo_loc_name attribute (attribute-specific, so
        # it does not match sequencing centres or submitters the way [All Fields] does). It misses BioSamples
        # whose geo_loc_name is empty or uses an unlisted spelling, so exhaustive searches leave it off by default.
        if target_countries and ena_country_prefilter_enabled(config, "ncbi_country_prefilter"):
            terms = ena_country_terms(sorted(target_countries))
            if terms:
                org_clause = f"({org_clause}) AND (" + " OR ".join(f'"{t}"[geo_loc_name]' for t in terms) + ")"
        return org_clause, target_countries

    @staticmethod
    def _parse_biosample_xml_elements(xml_bytes: bytes | str) -> list[dict[str, Any]]:
        content = xml_bytes.encode("utf-8") if isinstance(xml_bytes, str) else xml_bytes
        if not content or not content.strip():
            return []
        root = ET.fromstring(content)
        samples = [root] if root.tag == "BioSample" else list(root.findall(".//BioSample"))
        parsed: list[dict[str, Any]] = []
        for sample in samples:
            uid = str(sample.get("id", "")).strip()
            accession = str(sample.get("accession", "")).strip()
            if not accession:
                for id_el in sample.findall("./Ids/Id"):
                    if (id_el.get("db") or "").strip() == "BioSample" and id_el.text:
                        accession = id_el.text.strip()
                        break
            if not uid:
                uid = accession
            if not uid:
                continue
            attrs: dict[str, str] = {}
            for attr in sample.findall(".//Attributes/Attribute"):
                harmonized = (attr.get("harmonized_name") or "").strip().lower()
                raw_name = (attr.get("attribute_name") or "").strip().lower()
                key = (harmonized or raw_name).replace(" ", "_")
                val = (attr.text or "").strip()
                if key and val:
                    attrs[key] = val
            org_el = sample.find(".//Description/Organism")
            meta: dict[str, Any] = {
                "biosample_uid": uid,
                "biosample_accession": accession,
                "submission_date": str(sample.get("submission_date", "")).strip(),
                "last_update_date": str(sample.get("last_update", "")).strip(),
                "organism": (
                    (org_el.findtext("OrganismName") or "").strip()
                    if org_el is not None
                    else ""
                ),
                "taxid": str(org_el.get("taxonomy_id", "")).strip() if org_el is not None else "",
                **attrs,
            }
            for geo_key in (
                "geo_loc_name",
                "geographic_location_(country_and/or_sea)",
                "geographic_location",
                "country",
                "collection_country",
            ):
                if attrs.get(geo_key) and not meta.get("geo_loc_name"):
                    meta["geo_loc_name"] = attrs[geo_key]
            parsed.append(
                {
                    "biosample_uid": uid,
                    "biosample_accession": accession,
                    "status": "DISCOVERED",
                    "metadata": meta,
                }
            )
        return parsed

    def _link_biosamples_to_sra(self, biosample_uids: list[str]) -> list[dict[str, Any]]:
        if not biosample_uids:
            return []
        links: list[dict[str, Any]] = []
        batch_size = 50
        for start in range(0, len(biosample_uids), batch_size):
            batch = biosample_uids[start : start + batch_size]
            response = self._get(
                f"{EUTILS_URL}/elink.fcgi",
                {
                    "dbfrom": "biosample",
                    "db": "sra",
                    "id": batch if len(batch) > 1 else batch[0],
                    "retmode": "xml",
                    "email": self.email,
                    "api_key": self.api_key,
                },
            )
            root = ET.fromstring(response.content)
            for linkset in root.findall(".//LinkSet"):
                bs_ids = [
                    node.text.strip()
                    for node in linkset.findall("./IdList/Id")
                    if node.text and node.text.strip()
                ]
                if not bs_ids:
                    continue
                sra_ids = [
                    node.text.strip()
                    for node in linkset.findall("./LinkSetDb/Link/Id")
                    if node.text and node.text.strip()
                ]
                primary_bs = bs_ids[0]
                for sra_uid in sra_ids:
                    links.append(
                        {
                            "biosample_uid": primary_bs,
                            "sra_uid": sra_uid,
                            "run_accession": "",
                            "metadata": {"source": "biosample_elink"},
                        }
                    )
        return links

    def _search_ncbi_biosample_first(
        self,
        taxids: list[int],
        all_organisms: bool,
        strategy: str | None,
        max_results: int | None,
        config: dict[str, Any],
        database=None,
        search_id: str | None = None,
        resume: bool = False,
    ) -> list[dict[str, Any]]:
        biosample_query, target_countries = self._build_ncbi_biosample_query(
            taxids, all_organisms, config
        )
        search_settings = config.get("search", {})
        layout_filter = str(search_settings.get("library_layout", "ANY")).upper()
        platform_filter = {
            str(p).strip().upper()
            for p in search_settings.get("instrument_platforms", [])
            if str(p).strip()
        }

        checkpoint = (
            database.get_discovery_search(search_id)["providers"].get("NCBI", {})
            if database is not None and search_id and resume
            else {}
        )
        if checkpoint.get("status") in {"COMPLETE", "INCOMPLETE_LIMIT_REACHED"}:
            self._last_ncbi_pages_requested = 0
            self._last_ncbi_records_retrieved = checkpoint.get("records_retrieved", 0)
            self._last_ncbi_total_count = int(
                checkpoint.get("search_params", {}).get("count", 0)
            )
            self._last_ncbi_limit_reached = (
                checkpoint.get("status") == "INCOMPLETE_LIMIT_REACHED"
            )
            return []

        prior_cursor = checkpoint.get("cursor", {})
        prior_params = checkpoint.get("search_params", {})
        attempt_id = checkpoint.get("active_attempt_id")
        if database is not None and search_id and resume and not attempt_id and prior_params:
            database.ensure_active_discovery_attempt(search_id, "NCBI")
            checkpoint = database.get_discovery_search(search_id)["providers"].get("NCBI", {})
            prior_cursor = checkpoint.get("cursor", {})
            prior_params = checkpoint.get("search_params", {})
            attempt_id = checkpoint.get("active_attempt_id")

        def esearch_biosample() -> tuple[int, str, str]:
            return self._entrez_search("biosample", biosample_query)

        if prior_params.get("web_env") and prior_params.get("query_key"):
            bs_count = int(prior_params.get("biosample_count", prior_params.get("count", 0)))
            webenv = str(prior_params["web_env"])
            query_key = str(prior_params["query_key"])
        else:
            bs_count, webenv, query_key = esearch_biosample()
        if bs_count and (not webenv or not query_key):
            raise RuntimeError("NCBI BioSample ESearch did not return history identifiers")

        bs_page_size = min(100, max(1, int(self.ncbi_page_size)))
        base_params = {
            "route": "biosample_first",
            "query": biosample_query,
            "biosample_count": bs_count,
            "count": bs_count,
            "web_env": webenv,
            "query_key": query_key,
            "effective_page_size": bs_page_size,
        }
        if database is not None and search_id and not attempt_id:
            attempt_id = database.start_discovery_attempt(search_id, "NCBI", base_params)

        rows: list[dict[str, Any]] = []
        pages_requested = 0
        next_page_number = int(checkpoint.get("last_successful_page", -1)) + 1
        seen_run_accessions: set[str] = (
            set(database.get_discovery_provider_accessions(search_id, "NCBI"))
            if database is not None and search_id and resume
            else set()
        )
        runs_collected = len(seen_run_accessions)
        limit_reached = False
        history_replay_used = False
        bs_meta_by_acc: dict[str, dict[str, Any]] = {}
        bs_meta_by_uid: dict[str, dict[str, Any]] = {}
        if database is not None and search_id and attempt_id:
            for item in database.get_ncbi_biosamples(attempt_id):
                bs_meta_by_uid[item["biosample_uid"]] = {
                    **item["metadata"],
                    "biosample_accession": item["biosample_accession"],
                }
                if item["biosample_accession"]:
                    bs_meta_by_acc[item["biosample_accession"]] = item["metadata"]

        def run_matches_remote_filters(record: dict[str, Any]) -> bool:
            if strategy and str(record.get("library_strategy", "")).strip().upper() != strategy:
                return False
            if layout_filter in {"PAIRED", "SINGLE"}:
                rec_layout = str(record.get("library_layout", "")).upper()
                if layout_filter == "PAIRED" and "PAIR" not in rec_layout:
                    return False
                if layout_filter == "SINGLE" and "SINGLE" not in rec_layout:
                    return False
            if platform_filter:
                rec_plat = str(
                    record.get("instrument_platform", record.get("sequencing_platform", ""))
                ).strip().upper()
                if rec_plat not in platform_filter:
                    return False
            return True

        def fetch_sra_for_links(
            links: list[dict[str, Any]],
            next_bs_offset: int,
        ) -> None:
            nonlocal pages_requested, next_page_number, runs_collected, limit_reached
            if not links:
                return
            unique_sra_uids = list(dict.fromkeys(item["sra_uid"] for item in links))
            # Fetch one SRA UID at a time. RunInfo identifies BioSample
            # accession, not the originating SRA UID; individual requests
            # prevent cross-assignment when several UIDs share a batch.
            sra_batch_size = 1
            links_by_uid: dict[str, list[dict[str, Any]]] = {}
            for item in links:
                links_by_uid.setdefault(str(item["sra_uid"]), []).append(item)

            for idx in range(0, len(unique_sra_uids), sra_batch_size):
                if max_results is not None and runs_collected >= max_results:
                    limit_reached = True
                    return

                uid_batch = unique_sra_uids[idx : idx + sra_batch_size]
                uid = uid_batch[0]
                response = self._get(
                    f"{EUTILS_URL}/efetch.fcgi",
                    {
                        "db": "sra",
                        "id": uid,
                        "rettype": "runinfo",
                        "retmode": "text",
                        "email": self.email,
                        "api_key": self.api_key,
                    },
                )
                pages_requested += 1
                reader = csv.DictReader(io.StringIO(getattr(response, "text", "")))
                runinfo_rows = [
                    row for row in reader if str(row.get("Run", "")).strip()
                ]
                standardized = [self._standardize_ncbi(row) for row in runinfo_rows]

                filtered: list[dict[str, Any]] = []
                for rec in standardized:
                    acc = str(rec.get("run_accession", "")).strip()
                    if not acc or acc in seen_run_accessions:
                        continue
                    bs_acc = str(rec.get("biosample_accession", "")).strip()
                    bs_meta = bs_meta_by_acc.get(bs_acc, {})
                    for key in (
                        "submission_date", "last_update_date",
                        "geo_loc_name", "collection_date",
                    ):
                        if bs_meta.get(key) and not rec.get(key):
                            rec[key] = bs_meta[key]
                    if run_matches_remote_filters(rec):
                        filtered.append(rec)

                if max_results is not None:
                    remaining = max_results - runs_collected
                    if len(filtered) > remaining:
                        filtered = filtered[:remaining]
                        limit_reached = True

                if database is not None and search_id and resume and filtered:
                    cached = database.get_discovery_records_for_accessions(
                        search_id,
                        "NCBI",
                        [r["run_accession"] for r in filtered],
                    )
                    needs_enrichment = [
                        r for r in filtered
                        if r["run_accession"] not in cached
                        or cached[r["run_accession"]].get("metadata_status")
                        == "METADATA_RETRIEVAL_FAILED"
                    ]
                    newly_enriched = self.enrich_ncbi_records(
                        needs_enrichment,
                        batch_size=self.ncbi_enrichment_batch_size,
                    )
                    by_acc = {r["run_accession"]: r for r in newly_enriched}
                    enriched = [
                        cached.get(r["run_accession"])
                        if r["run_accession"] in cached
                        and r["run_accession"] not in by_acc
                        else by_acc.get(r["run_accession"], r)
                        for r in filtered
                    ]
                elif filtered:
                    enriched = self.enrich_ncbi_records(
                        filtered,
                        batch_size=self.ncbi_enrichment_batch_size,
                    )
                else:
                    enriched = []

                for rec in enriched:
                    seen_run_accessions.add(rec["run_accession"])
                runs_collected += len(enriched)

                if database is not None and search_id and attempt_id:
                    # Only associate a run when its BioSample accession
                    # matches the BioSample linked to this exact SRA UID.
                    matching_links = []
                    uid_links = links_by_uid.get(uid, [])
                    for rec in enriched:
                        run_bs_acc = str(
                            rec.get("biosample_accession", "")
                        ).strip()
                        if not run_bs_acc:
                            continue
                        for link in uid_links:
                            bs_meta = bs_meta_by_uid.get(
                                str(link["biosample_uid"]), {}
                            )
                            expected_bs_acc = str(
                                bs_meta.get("biosample_accession", "")
                            ).strip()
                            if expected_bs_acc and expected_bs_acc == run_bs_acc:
                                matching_links.append({
                                    **link,
                                    "run_accession": rec["run_accession"],
                                })

                    cursor = {
                        "stage": "sra_fetch",
                        "biosample_retstart": next_bs_offset,
                        "pending_sra_uids": unique_sra_uids[
                            idx + sra_batch_size :
                        ],
                    }

                    if matching_links:
                        database.save_ncbi_biosample_run_links(
                            search_id,
                            attempt_id,
                            matching_links,
                            base_params,
                            cursor,
                        )

                    database.save_ncbi_sra_uid_batch(
                        search_id,
                        attempt_id,
                        [{
                            "sra_uid": uid,
                            "status": (
                                "FETCHED" if filtered
                                else "FETCHED_NO_MATCHING_RUNS"
                            ),
                            "metadata": {
                                "source": "biosample_elink",
                                "runinfo_rows": len(runinfo_rows),
                                "matching_wgs_runs": len(filtered),
                            },
                        }],
                        base_params,
                        cursor,
                    )

                    if enriched:
                        database.save_ncbi_discovery_attempt_page(
                            search_id,
                            attempt_id,
                            enriched,
                            base_params,
                            {
                                "stage": "biosample_search",
                                "biosample_retstart": next_bs_offset,
                            },
                            next_page_number,
                        )
                        next_page_number += 1
                else:
                    rows.extend(enriched)

                if max_results is not None and runs_collected >= max_results:
                    limit_reached = True
                    return

        def link_and_fetch_biosamples(
            bs_uids: list[str],
            next_bs_offset: int,
        ) -> None:
            if not bs_uids or (max_results is not None and runs_collected >= max_results):
                return
            links = self._link_biosamples_to_sra(bs_uids)
            if not links:
                if database is not None and search_id:
                    database.update_discovery_provider_checkpoint(
                        search_id,
                        "NCBI",
                        base_params,
                        {"stage": "biosample_search", "biosample_retstart": next_bs_offset},
                    )
                return
            unique_sra_uids = list(dict.fromkeys(item["sra_uid"] for item in links))
            if database is not None and search_id and attempt_id:
                sra_entries = [
                    {
                        "sra_uid": item["sra_uid"],
                        "biosample_uid": item["biosample_uid"],
                        "status": "LINKED",
                        "metadata": {"source": "biosample_elink"},
                    }
                    for item in links
                ]
                database.save_ncbi_sra_uid_batch(
                    search_id,
                    attempt_id,
                    sra_entries,
                    base_params,
                    {
                        "stage": "sra_fetch",
                        "biosample_retstart": next_bs_offset,
                        "pending_sra_uids": unique_sra_uids,
                    },
                )
                database.save_ncbi_biosample_run_links(
                    search_id,
                    attempt_id,
                    links,
                    base_params,
                    {
                        "stage": "sra_fetch",
                        "biosample_retstart": next_bs_offset,
                        "pending_sra_uids": unique_sra_uids,
                    },
                )
            fetch_sra_for_links(links, next_bs_offset)

        bs_offset = int(prior_cursor.get("biosample_retstart", 0))
        if resume and database is not None and search_id and attempt_id:
            stage = prior_cursor.get("stage", "")
            if stage == "biosample_linking" and prior_cursor.get("pending_biosample_uids"):
                link_and_fetch_biosamples(
                    list(prior_cursor["pending_biosample_uids"]),
                    bs_offset,
                )
            elif stage == "sra_fetch" and prior_cursor.get("pending_sra_uids"):
                existing_links = database.get_ncbi_biosample_run_links(attempt_id)
                pending_set = set(prior_cursor["pending_sra_uids"])
                pending_links = [
                    lnk for lnk in existing_links if lnk["sra_uid"] in pending_set
                ]
                if not pending_links:
                    staged_uids = database.get_ncbi_sra_uids(attempt_id)
                    pending_links = [
                        {
                            "biosample_uid": item["biosample_uid"],
                            "sra_uid": item["sra_uid"],
                            "run_accession": "",
                        }
                        for item in staged_uids
                        if item["sra_uid"] in pending_set
                        and item.get("biosample_uid")
                    ]
                if not pending_links:
                    raise RuntimeError(
                        "Cannot resume NCBI SRA fetch: pending SRA UIDs "
                        "have no persisted BioSample association. "
                        "The UIDs remain checkpointed for recovery."
                    )
                fetch_sra_for_links(pending_links, bs_offset)

        while bs_offset < bs_count and not (
            max_results is not None and runs_collected >= max_results
        ):
            requested = min(bs_page_size, bs_count - bs_offset)
            try:
                response = self._entrez_fetch(
                    "biosample", webenv, query_key, bs_offset, requested, retmode="xml"
                )
            except requests.RequestException as exc:
                if (
                    database is not None
                    and search_id
                    and resume
                    and not history_replay_used
                    and _is_expired_ncbi_history(exc)
                ):
                    bs_count, webenv, query_key = esearch_biosample()
                    bs_offset = 0
                    history_replay_used = True
                    base_params.update(
                        {"biosample_count": bs_count, "count": bs_count, "web_env": webenv, "query_key": query_key}
                    )
                    attempt_id = database.start_discovery_attempt(search_id, "NCBI", base_params)
                    next_page_number = 0
                    continue
                raise

            parsed_biosamples = self._parse_biosample_xml_elements(response.content)
            next_bs_offset = bs_offset + requested
            matched_biosamples: list[dict[str, Any]] = []
            for entry in parsed_biosamples:
                meta = entry["metadata"]
                # Stage all organism-matched BioSamples first. Apply sample-origin
                # geography only after exact BioSample-to-SRA linkage is available.
                bs_meta_by_uid[entry["biosample_uid"]] = meta
                if entry["biosample_accession"]:
                    bs_meta_by_acc[entry["biosample_accession"]] = meta
                matched_biosamples.append(entry)

            if matched_biosamples:
                bs_uids = [item["biosample_uid"] for item in matched_biosamples]
                if database is not None and search_id and attempt_id:
                    database.save_ncbi_biosample_batch(
                        search_id,
                        attempt_id,
                        matched_biosamples,
                        base_params,
                        {
                            "stage": "biosample_linking",
                            "biosample_retstart": next_bs_offset,
                            "pending_biosample_uids": bs_uids,
                        },
                    )
                link_and_fetch_biosamples(bs_uids, next_bs_offset)
            elif database is not None and search_id:
                database.update_discovery_provider_checkpoint(
                    search_id,
                    "NCBI",
                    base_params,
                    {"stage": "biosample_search", "biosample_retstart": next_bs_offset},
                )
            bs_offset = next_bs_offset

        if max_results is not None and runs_collected >= max_results and bs_offset < bs_count:
            limit_reached = True
        self._last_ncbi_pages_requested = pages_requested
        self._last_ncbi_total_count = runs_collected if not limit_reached else max(runs_collected, bs_count)
        self._last_ncbi_limit_reached = limit_reached
        if database is not None and search_id:
            active_counts = database.get_active_attempt_counts(search_id, "NCBI")
            self._last_ncbi_records_retrieved = active_counts["records_retrieved"]
            final_status = "INCOMPLETE_LIMIT_REACHED" if limit_reached else "COMPLETE"
            database.set_discovery_provider_status(search_id, "NCBI", final_status)
            return []
        self._last_ncbi_records_retrieved = len(rows)
        return rows

    @staticmethod
    def _standardize_ncbi(row: dict[str, Any]) -> dict[str, Any]:
        result = dict(row)
        try:
            spot_length = float(row.get("avgLength", ""))
            reads_per_spot = 2 if "PAIR" in str(row.get("LibraryLayout", "")).upper() else 1
            read_length = str(spot_length / reads_per_spot)
        except (TypeError, ValueError):
            spot_length = ""
            read_length = ""
        result.update(
            {
                "run_accession": row.get("Run", ""),
                "experiment_accession": row.get("Experiment", ""),
                "biosample_accession": row.get("BioSample", ""),
                "bioproject_accession": row.get("BioProject", ""),
                "taxid": row.get("TaxID", ""),
                "organism": row.get("ScientificName", ""),
                "sequencing_platform": row.get("Platform", ""),
                "instrument_model": row.get("Model", ""),
                "library_strategy": row.get("LibraryStrategy", ""),
                "library_source": row.get("LibrarySource", ""),
                "library_selection": row.get("LibrarySelection", ""),
                "library_layout": row.get("LibraryLayout", ""),
                "read_count": row.get("spots", ""),
                "base_count": row.get("bases", ""),
                "avg_read_length": read_length,
                "avg_length_per_spot": str(spot_length),
                "size_mb": row.get("size_MB", ""),
                "release_date": row.get("ReleaseDate", ""),
                "load_date": row.get("LoadDate", ""),
                "source_database": "NCBI",
                "raw_ncbi_runinfo": dict(row),
            }
        )
        return _annotate_platform(result)

    @staticmethod
    def _xml_text(node: ET.Element | None, path: str) -> str:
        if node is None:
            return ""
        value = node.findtext(path, "")
        return value.strip() if value else ""

    def enrich_ncbi_records(
        self, records: list[dict[str, Any]], batch_size: int = 20
    ) -> list[dict[str, Any]]:
        """Attach SRA experiment, sample, study, and run metadata in batched requests."""
        if not records:
            return records
        if batch_size < 1:
            raise ValueError("NCBI metadata batch size must be at least one")

        by_accession = {
            str(record.get("run_accession", "")).strip(): record
            for record in records
            if str(record.get("run_accession", "")).strip()
        }
        accessions = list(by_accession)

        def fetch_packages(batch: list[str]) -> list[ET.Element]:
            try:
                response = self._get(
                    f"{EUTILS_URL}/efetch.fcgi",
                    {
                        "db": "sra",
                        "id": ",".join(batch),
                        "retmode": "xml",
                        "email": self.email,
                        "api_key": self.api_key,
                    },
                )
            except requests.HTTPError as exc:
                status_code = (
                    exc.response.status_code
                    if exc.response is not None
                    else None
                )

                # Recover only from HTTP 400.
                if status_code != 400:
                    raise

                # Split multi-accession batches to isolate the
                # accession responsible for the HTTP 400 response.
                if len(batch) > 1:
                    midpoint = len(batch) // 2

                    logging.getLogger("WGSDataPipeline").warning(
                        "NCBI SRA EFetch returned HTTP 400 for a batch "
                        "of %d runs; retrying as smaller batches.",
                        len(batch),
                    )

                    return (
                        fetch_packages(batch[:midpoint])
                        + fetch_packages(batch[midpoint:])
                    )

                # A single accession failed. NCBI's EFetch is documented for UIDs; run accessions are
                # accepted only sometimes. Resolve the accession to its UID and fetch by UID before giving up.
                accession = batch[0]
                record = by_accession[accession]
                try:
                    found = self._get(f"{EUTILS_URL}/esearch.fcgi", {
                        "db": "sra", "term": f"{accession}[Accession]", "retmode": "json",
                        "email": self.email, "api_key": self.api_key}).json()
                    uids = found.get("esearchresult", {}).get("idlist", [])
                    if uids:
                        again = self._get(f"{EUTILS_URL}/efetch.fcgi", {
                            "db": "sra", "id": ",".join(uids), "retmode": "xml",
                            "email": self.email, "api_key": self.api_key})
                        packages = ET.fromstring(again.content).findall(".//EXPERIMENT_PACKAGE")
                        if packages:
                            return packages
                except (requests.RequestException, ET.ParseError, ValueError, KeyError, AttributeError):
                    pass

                record["metadata_status"] = "METADATA_RETRIEVAL_FAILED"
                record["metadata_error"] = (
                    f"NCBI SRA EFetch returned HTTP 400: {exc}"
                )

                logging.getLogger("WGSDataPipeline").error(
                    "Could not enrich NCBI metadata for %s: HTTP 400: %s",
                    accession,
                    exc,
                )
                return []

            try:
                root = ET.fromstring(response.content)

            except ET.ParseError as exc:
                # Preserve existing malformed-XML recovery.
                if len(batch) > 1:
                    midpoint = len(batch) // 2

                    logging.getLogger("WGSDataPipeline").warning(
                        "Malformed NCBI SRA XML for a batch of %d runs; "
                        "retrying as smaller batches.",
                        len(batch),
                    )

                    return (
                        fetch_packages(batch[:midpoint])
                        + fetch_packages(batch[midpoint:])
                    )

                accession = batch[0]
                record = by_accession[accession]

                record["metadata_status"] = "METADATA_RETRIEVAL_FAILED"
                record["metadata_error"] = (
                    f"Malformed NCBI SRA XML: {exc}"
                )

                logging.getLogger("WGSDataPipeline").error(
                    "Could not enrich NCBI metadata for %s: "
                    "malformed SRA XML: %s",
                    accession,
                    exc,
                )
                return []

            return root.findall(".//EXPERIMENT_PACKAGE")

        for offset in range(0, len(accessions), batch_size):
            batch = accessions[offset : offset + batch_size]
            for package in fetch_packages(batch):
                experiment = package.find("./EXPERIMENT")
                sample = package.find("./SAMPLE")
                study = package.find("./STUDY")
                for run in package.findall("./RUN_SET/RUN"):
                    accession = str(run.get("accession", "")).strip()
                    record = by_accession.get(accession)
                    if record is None:
                        continue

                    sample_attributes = {
                        " ".join((attribute.findtext("TAG") or "").casefold().replace("_", " ").split()):
                        (attribute.findtext("VALUE") or "").strip()
                        for attribute in package.findall(".//SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE")
                        if attribute.findtext("TAG")
                    }
                    attribute_aliases = {
                        "geo loc name": "geo_loc_name",
                        "geographic location": "geographic_location",
                        "geographic location (country and/or sea)": "geo_loc_name",
                        "geographic location (country and or sea)": "geo_loc_name",
                        "country": "country",
                        "collection country": "collection_country",
                        "collection date": "collection_date",
                        "isolation source": "isolation_source",
                        "lat lon": "lat_lon",
                        "collected by": "collected_by",
                        "host disease": "host_disease",
                        "host scientific name": "host_scientific_name",
                        "antimicrobial resistance": "antimicrobial_resistance",
                    }
                    normalized_attributes = {
                        attribute_aliases.get(key, key.replace(" ", "_")): value
                        for key, value in sample_attributes.items()
                    }
                    if normalized_attributes:
                        record["biosample_attributes"] = dict(normalized_attributes)
                    for field in (
                        "strain",
                        "isolate",
                        "host",
                        "host_scientific_name",
                        "host_disease",
                        "isolation_source",
                        "collection_date",
                        "geo_loc_name",
                        "country",
                        "collection_country",
                        "geographic_location",
                        "lat_lon",
                        "collected_by",
                        "serovar",
                        "serotype",
                        "antimicrobial_resistance",
                    ):
                        if normalized_attributes.get(field):
                            record[field] = normalized_attributes[field]
                    if not record.get("collection_country"):
                        for geo_key in ("geo_loc_name", "country", "geographic_location"):
                            if record.get(geo_key):
                                record["collection_country"] = record[geo_key]
                                break

                    if sample is not None:
                        record["sample_title"] = (
                            self._xml_text(sample, "./TITLE")
                            or record.get("sample_title", "")
                        )
                        if sample.get("submission_date") and not record.get("submission_date"):
                            record["submission_date"] = sample.get("submission_date", "")
                        if sample.get("last_update") and not record.get("last_update_date"):
                            record["last_update_date"] = sample.get("last_update", "")
                        record["biosample_accession"] = next(
                            (
                                external.text.strip()
                                for external in sample.findall(
                                    "./IDENTIFIERS/EXTERNAL_ID"
                                )
                                if external.get("namespace", "").casefold() == "biosample"
                                and external.text
                            ),
                            record.get("biosample_accession", ""),
                        )
                        record["organism"] = (
                            self._xml_text(sample, "./SAMPLE_NAME/SCIENTIFIC_NAME")
                            or record.get("organism", "")
                        )
                        record["taxid"] = (
                            self._xml_text(sample, "./SAMPLE_NAME/TAXON_ID")
                            or record.get("taxid", "")
                        )
                    if experiment is not None:
                        record["experiment_accession"] = experiment.get(
                            "accession", record.get("experiment_accession", "")
                        )
                        record["experiment_title"] = self._xml_text(
                            experiment, "./TITLE"
                        ) or record.get("experiment_title", "")
                        descriptor = experiment.find("./DESIGN/LIBRARY_DESCRIPTOR")
                        record["library_strategy"] = self._xml_text(
                            descriptor, "./LIBRARY_STRATEGY"
                        ) or record.get("library_strategy", "")
                        record["library_source"] = self._xml_text(
                            descriptor, "./LIBRARY_SOURCE"
                        ) or record.get("library_source", "")
                        record["library_selection"] = self._xml_text(
                            descriptor, "./LIBRARY_SELECTION"
                        ) or record.get("library_selection", "")
                        layout = descriptor.find("./LIBRARY_LAYOUT") if descriptor is not None else None
                        if layout is not None and len(layout):
                            record["library_layout"] = str(layout[0].tag).upper()
                        platform = experiment.find("./PLATFORM")
                        if platform is not None and len(platform):
                            platform_name = str(platform[0].tag).upper()
                            instrument_model = self._xml_text(
                                platform, f"./{platform[0].tag}/INSTRUMENT_MODEL"
                            )
                            record["instrument_platform"] = platform_name
                            record["sequencing_platform"] = platform_name
                            record["instrument_model"] = instrument_model or record.get(
                                "instrument_model", ""
                            )
                    if study is not None:
                        record["study_title"] = self._xml_text(
                            study, "./DESCRIPTOR/STUDY_TITLE"
                        )
                        record["study_abstract"] = (
                            self._xml_text(study, "./DESCRIPTOR/STUDY_ABSTRACT")
                            or self._xml_text(study, "./DESCRIPTOR/STUDY_DESCRIPTION")
                            or record.get("study_abstract", "")
                        )
                        record["bioproject_accession"] = next(
                            (
                                external.text.strip()
                                for external in study.findall(
                                    "./IDENTIFIERS/EXTERNAL_ID"
                                )
                                if external.get("namespace", "").casefold() == "bioproject"
                                and external.text
                            ),
                            record.get("bioproject_accession", ""),
                        )
                        publications = [
                            {
                                "database": self._xml_text(link, "./DB"),
                                "id": self._xml_text(link, "./ID"),
                            }
                            for link in study.findall(".//STUDY_LINKS//XREF_LINK")
                        ]
                        record["publication_information"] = publications
                        record["pubmed_id"] = ";".join(
                            publication["id"]
                            for publication in publications
                            if publication["database"].casefold() == "pubmed"
                        )
                        record["publication_doi"] = ";".join(
                            publication["id"]
                            for publication in publications
                            if publication["database"].casefold() == "doi"
                        )

                    record["read_count"] = run.get(
                        "total_spots", record.get("read_count", "")
                    )
                    record["base_count"] = run.get(
                        "total_bases", record.get("base_count", "")
                    )
                    record["ncbi_fastq_files"] = [
                        dict(file.attrib)
                        for file in run.findall(".//SRAFiles/SRAFile")
                        if file.get("semantic_name", "").casefold() == "fastq"
                    ]
                    record["raw_ncbi_sra_metadata"] = ET.tostring(
                        package, encoding="unicode"
                    )
                    record["metadata_status"] = "METADATA_RETRIEVED"
                    _annotate_platform(record)
        return records

    def search(
        self,
        config: dict[str, Any],
        taxids: list[int],
        database=None,
        search_id: str | None = None,
        resume: bool = False,
    ) -> list[dict[str, Any]]:
        settings = config.get("search", {})
        organism = config.get("organism", {})
        all_organisms = bool(organism.get("all_organisms", False))
        strategy = str(settings.get("library_strategy") or "").strip().upper() or None
        max_results = settings.get("max_results")
        discovery_mode = str(settings.get("discovery_mode", "")).strip().lower()
        if not discovery_mode:
            discovery_mode = "bounded" if max_results is not None else "exhaustive"
        if discovery_mode not in {"bounded", "exhaustive"}:
            raise ValueError("search.discovery_mode must be bounded or exhaustive")
        if discovery_mode == "exhaustive":
            max_results = None
        elif max_results is None:
            raise ValueError(
                "Bounded discovery requires search.max_results to be a positive integer"
            )
        sources = {str(source).upper() for source in settings.get("sources", ["ENA", "NCBI"])}
        invalid_sources = sources - {"ENA", "NCBI"}
        if invalid_sources or not sources:
            raise ValueError(f"search.sources must contain ENA and/or NCBI, got {sorted(sources)}")
        if max_results is not None and int(max_results) < 1:
            raise ValueError("search.max_results must be positive or null")

        max_results = int(max_results) if max_results is not None else None

        geography = config.get("geography", {}) if isinstance(config, dict) else {}
        geography_configured = bool(resolve_geography_selection(geography))
        # Retrieve all provider candidates when geography is active. The
        # configured max_results is still applied after local filtering.
        provider_max_results = None if geography_configured else max_results
        # ENA applies the country filter server-side, so a bounded search can stop early: fetch a multiple of the
        # requested size (some candidates fail the local re-check) instead of every candidate in the region.
        overfetch = max(1, int(config.get("search", {}).get("bounded_overfetch", 5))) if isinstance(config, dict) else 5
        ena_max_results = (
            max_results * overfetch
            if (geography_configured and max_results is not None and ena_country_prefilter_enabled(config))
            else provider_max_results
        )

        self._search_request_counts = {"ENA": 0, "NCBI": 0}
        self._last_ena_pages_requested = 0
        self._last_ncbi_pages_requested = 0
        self._last_ena_records_retrieved = 0
        self._last_ncbi_records_retrieved = 0
        self._last_ncbi_total_count = 0
        self._last_ena_limit_reached = False
        self._last_ncbi_limit_reached = False
        self._last_ena_reported_total = None

        if database is not None and search_id:
            if not resume:
                database.create_discovery_search(
                    search_id,
                    self.search_cache_key(config, taxids),
                    config,
                    sorted(sources),
                )

        records: list[dict[str, Any]] = []
        try:
            if "ENA" in sources:
                if database is not None and search_id:
                    records.extend(
                        self.search_ena(
                            taxids,
                            all_organisms,
                            strategy,
                            ena_max_results,
                            config,
                            database=database,
                            search_id=search_id,
                            resume=resume,
                        )
                    )
                else:
                    records.extend(
                        self.search_ena(
                            taxids, all_organisms, strategy, ena_max_results, config
                        )
                    )
            if "NCBI" in sources:
                ncbi_sig = inspect.signature(self.search_ncbi)
                accepts_kwargs = any(
                    p.kind == inspect.Parameter.VAR_KEYWORD
                    for p in ncbi_sig.parameters.values()
                )
                ncbi_kwargs: dict[str, Any] = {}
                if database is not None and search_id:
                    if accepts_kwargs or "database" in ncbi_sig.parameters:
                        ncbi_kwargs["database"] = database
                    if accepts_kwargs or "search_id" in ncbi_sig.parameters:
                        ncbi_kwargs["search_id"] = search_id
                    if accepts_kwargs or "resume" in ncbi_sig.parameters:
                        ncbi_kwargs["resume"] = resume
                if accepts_kwargs or "config" in ncbi_sig.parameters:
                    ncbi_kwargs["config"] = config
                records.extend(
                    self.search_ncbi(
                        taxids,
                        all_organisms,
                        strategy,
                        provider_max_results,
                        **ncbi_kwargs,
                    )
                )
        except Exception as exc:
            if database is not None and search_id:
                state = database.get_discovery_search(search_id)
                search_status = (
                    "INCOMPLETE"
                    if isinstance(exc, ProviderResponseIncomplete)
                    else "INTERRUPTED"
                )
                for provider, progress in state["providers"].items():
                    if progress["status"] in {"PENDING", "RUNNING"}:
                        database.set_discovery_provider_status(
                            search_id,
                            provider,
                            search_status
                            if isinstance(exc, ProviderResponseIncomplete)
                            and progress["status"] == "RUNNING"
                            else "INTERRUPTED",
                            str(exc),
                        )
                database.finish_discovery_search(search_id, search_status)
            self._search_request_counts = None
            raise

        reconciliation_started = time.perf_counter()
        database_reconciliation = database is not None and bool(search_id)
        if database_reconciliation:
            provider_states = database.get_discovery_search(search_id)["providers"]
            for provider, progress in provider_states.items():
                if provider == "ENA":
                    self._last_ena_records_retrieved = progress["records_retrieved"]
                    self._last_ena_pages_requested = (
                        self._last_ena_pages_requested
                        or max(progress["last_successful_page"] + 1, 0)
                    )
                    self._last_ena_limit_reached = (
                        progress["status"] == "INCOMPLETE_LIMIT_REACHED"
                    )
                elif provider == "NCBI":
                    self._last_ncbi_records_retrieved = progress["records_retrieved"]
                    self._last_ncbi_pages_requested = (
                        self._last_ncbi_pages_requested
                        or max(progress["last_successful_page"] + 1, 0)
                    )
                    self._last_ncbi_limit_reached = (
                        progress["status"] == "INCOMPLETE_LIMIT_REACHED"
                    )
                    self._last_ncbi_total_count = int(
                        progress["search_params"].get("count", 0)
                    )
            discovery_counts = database.get_discovery_record_counts(search_id)
            provider_records_before_reconciliation = discovery_counts[
                "provider_records"
            ]
            total_unique_runs = discovery_counts["unique_runs"]
            duplicate_records_reconciled = (
                provider_records_before_reconciliation - total_unique_runs
            )
            contributions = {
                "ENA": discovery_counts["ena_unique_runs"],
                "NCBI": discovery_counts["ncbi_unique_runs"],
            }
            provider_reported_totals = {
                "ENA": provider_states.get("ENA", {})
                .get("search_params", {})
                .get("provider_reported_total"),
                "NCBI": provider_states.get("NCBI", {})
                .get("search_params", {})
                .get("count"),
            }
        else:
            provider_records_before_reconciliation = len(records)
            reconciled: dict[str, dict[str, Any]] = {}
            duplicate_records_reconciled = 0
            for record in records:
                accession = str(record.get("run_accession", "")).strip()
                if not accession:
                    continue
                previous = reconciled.get(accession)
                if previous is None:
                    first = dict(record)
                    source = str(record.get("source_database", ""))
                    first["source_databases"] = [source] if source else []
                    reconciled[accession] = first
                    continue
                duplicate_records_reconciled += 1
                merged = dict(previous)
                for key, value in record.items():
                    if value not in (None, "") and merged.get(key) in (None, ""):
                        merged[key] = value
                source_set = set(merged.get("source_databases", []))
                source = str(record.get("source_database", ""))
                if source:
                    source_set.add(source)
                merged["source_databases"] = sorted(source_set)
                merged["source_database"] = (
                    "BOTH"
                    if {"ENA", "NCBI"}.issubset(source_set)
                    else next(iter(source_set), "")
                )
                reconciled[accession] = merged
            total_unique_runs = len(reconciled)
            provider_queues = {"ENA": [], "NCBI": []}
            for accession, record in reconciled.items():
                memberships = set(record.get("source_databases", []))
                if not memberships:
                    source = str(record.get("source_database", "")).upper()
                    memberships = {"ENA", "NCBI"} if source == "BOTH" else {source}
                for provider in provider_queues:
                    if provider in memberships:
                        provider_queues[provider].append(accession)
            contributions = {
                provider: sum(
                    provider in set(record.get("source_databases", []))
                    for record in reconciled.values()
                )
                for provider in provider_queues
            }
            provider_reported_totals = {
                "ENA": None,
                "NCBI": self._last_ncbi_total_count
                if "NCBI" in sources
                else None,
            }

        ordering_seed = json.dumps(
            {
                "taxids": sorted(taxids),
                "search": settings,
                "geography": config.get("geography", {}),
            },
            sort_keys=True,
            default=str,
        )
        start_provider = (
            "ENA" if int(hashlib.sha256(ordering_seed.encode()).hexdigest()[-1], 16) % 2 == 0
            else "NCBI"
        )
        provider_order = [start_provider, "NCBI" if start_provider == "ENA" else "ENA"]
        results: list[dict[str, Any]] = []
        if database_reconciliation:
            for _, provider_records in database.iter_discovery_records_interleaved(
                search_id, start_provider
            ):
                results.append(
                    _annotate_platform(
                        self._merge_provider_records(provider_records)
                    )
                )
        else:
            positions = {"ENA": 0, "NCBI": 0}
            selected_accessions: set[str] = set()
            ordered_accessions: list[str] = []
            while len(selected_accessions) < total_unique_runs:
                progressed = False
                for provider in provider_order:
                    queue = provider_queues[provider]
                    while positions[provider] < len(queue):
                        accession = queue[positions[provider]]
                        positions[provider] += 1
                        if accession not in selected_accessions:
                            selected_accessions.add(accession)
                            ordered_accessions.append(accession)
                            progressed = True
                            break
                if not progressed:
                    break
            results = [
                _annotate_platform(reconciled[accession])
                for accession in ordered_accessions
            ]
        reconciliation_seconds = time.perf_counter() - reconciliation_started

        provider_truncated = {
            "ENA": self._last_ena_limit_reached if "ENA" in sources else False,
            "NCBI": self._last_ncbi_limit_reached if "NCBI" in sources else False,
        }
        provider_actual_totals = {
            "ENA": self._last_ena_records_retrieved if "ENA" in sources else 0,
            "NCBI": self._last_ncbi_records_retrieved if "NCBI" in sources else 0,
        }
        provider_total_discrepancies = {
            provider: (
                int(provider_reported_totals[provider])
                - provider_actual_totals[provider]
                if provider_reported_totals[provider] is not None
                else None
            )
            for provider in ("ENA", "NCBI")
        }
        self.last_search_stats = {
            "discovery_mode": discovery_mode,
            "requested_max_unique_runs": max_results,
            "provider_records_retrieved": {
                "ENA": self._last_ena_records_retrieved,
                "NCBI": self._last_ncbi_records_retrieved,
            },
            "provider_pages_requested": {
                "ENA": self._last_ena_pages_requested,
                "NCBI": self._last_ncbi_pages_requested,
            },
            "additional_provider_pages_possible": dict(provider_truncated),
            "provider_api_requests": dict(self._search_request_counts),
            "provider_records_before_reconciliation": provider_records_before_reconciliation,
            "ncbi_search_result_count": (
                self._last_ncbi_total_count if "NCBI" in sources else None
            ),
            "provider_reported_totals": provider_reported_totals,
            "provider_total_discrepancies": provider_total_discrepancies,
            "provider_exhaustion_confirmed": {
                provider: (
                    not provider_truncated[provider]
                    and (
                        provider_reported_totals[provider] is None
                        or provider_total_discrepancies[provider] == 0
                    )
                )
                if provider in sources
                else None
                for provider in ("ENA", "NCBI")
            },
            "duplicate_run_records_reconciled": duplicate_records_reconciled,
            "unique_canonical_runs_before_limit": total_unique_runs,
            "unique_canonical_candidates_returned": len(results),
            "unique_canonical_runs_returned": len(results),
            "unique_runs_contributed_by_provider": contributions,
            "selected_run_memberships_by_provider": contributions,
            "selection_strategy": "deterministic_provider_interleaving",
            "selection_start_provider": start_provider,
            "reconciliation_seconds": reconciliation_seconds,
            "metadata_retrieval_failures": sum(
                record.get("metadata_status") == "METADATA_RETRIEVAL_FAILED"
                for record in results
            ),
            "provider_limit_reached": provider_truncated,
            "provider_records_remaining_estimate": {
                "ENA": None if provider_truncated["ENA"] else 0,
                "NCBI": (
                    max(0, self._last_ncbi_total_count - self._last_ncbi_records_retrieved)
                    if "NCBI" in sources
                    else 0
                ),
            },
            "discovery_complete": (
                not any(provider_truncated.values())
                and all(
                    progress["status"] == "COMPLETE"
                    for provider, progress in (
                        database.get_discovery_search(search_id)["providers"].items()
                        if database_reconciliation
                        else []
                    )
                    if provider in sources
                )
            ),
            "cached": False,
        }
        if database is not None and search_id:
            final_status = (
                "INCOMPLETE_LIMIT_REACHED"
                if any(provider_truncated.values())
                else "COMPLETE"
            )
            database.finish_discovery_search(search_id, final_status)
        self._search_request_counts = None
        return results

    @staticmethod
    def _merge_provider_records(
        records: list[dict[str, Any]],
    ) -> dict[str, Any]:
        merged: dict[str, Any] = {}
        sources: set[str] = set()
        for record in records:
            if not merged:
                merged = dict(record)
            else:
                for key, value in record.items():
                    if value not in (None, "") and merged.get(key) in (None, ""):
                        merged[key] = value
            source = str(record.get("source_database", "")).upper()
            if source:
                sources.add(source)
        merged["source_databases"] = sorted(sources)
        merged["source_database"] = (
            "BOTH" if {"ENA", "NCBI"}.issubset(sources) else next(iter(sources), "")
        )
        return merged

    @staticmethod
    def search_cache_key(config: dict[str, Any], taxids: list[int]) -> str:
        payload = {
            "taxids": sorted(taxids),
            "all_organisms": bool(config.get("organism", {}).get("all_organisms")),
            "search": config.get("search", {}),
            "geography": config.get("geography", {}),
            "filters": config.get("filters", {}),
            "date_filter": config.get("date_filter", {}),
        }
        serialized = json.dumps(payload, sort_keys=True, default=str)
        return hashlib.sha256(serialized.encode("utf-8")).hexdigest()

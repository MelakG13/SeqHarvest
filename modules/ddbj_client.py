"""DDBJ Search client for DRA/SRA run metadata.

STATUS: UNVERIFIED AGAINST THE LIVE SERVICE. The development sandbox cannot reach ddbj.nig.ac.jp, so the endpoint
layout below (base URL, path, parameter names, JSON shapes) follows DDBJ's public documentation only. Everything that
can differ is configurable (``adapters.ddbj`` options) and the parser is tolerant about field names, but it fails
explicitly (``DdbjError``) on a response shape it does not recognise instead of returning an empty, plausible-looking
result. Use ``validation/compare_repositories.py --probe-ddbj`` on a machine with access to confirm it.

Known service limits taken into account: a query can return at most 10,000 records (``MAX_HITS``); when the reported total
reaches that cap the result is flagged *incomplete*, never presented as exhaustive. DDBJ mirrors INSDC (NCBI/ENA) records,
so most of what it returns is expected to overlap the other two repositories; its value is an independently operated index
and download route.
"""

from __future__ import annotations

import logging
from typing import Any, Iterator

from .adapters.http import HttpClient

log = logging.getLogger("UniversalRetrieval")

MAX_HITS = 10_000
DEFAULTS = {
    "base_url": "https://ddbj.nig.ac.jp/search/api",
    "run_path": "/entries/sra-run/",
    "biosample_path": "/entries/biosample/{accession}",
    "organism_param": "organism",
    "text_param": "keywords",
    "taxid_param": "taxonomyId",
    "page_param": "page",
    "page_size_param": "perPage",
    "page_size": 100,
    "first_page": 1,
}
_LIST_KEYS = ("items", "entries", "hits", "results", "data")
_TOTAL_KEYS = ("total", "totalCount", "count", "numFound", "hitsTotal")


class DdbjError(RuntimeError):
    """The DDBJ service could not be queried, or answered in a shape this client does not understand."""


def _first(d: dict[str, Any], *keys: str, default: Any = "") -> Any:
    for k in keys:
        v = d.get(k)
        if v not in (None, "", [], {}):
            return v
    return default


def _text(v: Any) -> str:
    if isinstance(v, dict):
        v = _first(v, "name", "value", "text", "label", default="")
    if isinstance(v, list):
        return ";".join(filter(None, (_text(x) for x in v)))
    return "" if v is None else str(v)


def _xref(entry: dict[str, Any], *keys: str) -> str:
    """Related accession given either as a plain field or as a dbXrefs list of {identifier,type}."""
    v = _first(entry, *keys, default="")
    if v:
        return _text(v)
    wanted = {k.lower() for k in keys}
    for x in entry.get("dbXrefs", []) or []:
        if isinstance(x, dict) and str(x.get("type", "")).lower().replace("_", "-") in wanted:
            return str(x.get("identifier", ""))
    return ""


def normalize_run(entry: dict[str, Any]) -> dict[str, Any]:
    """One DDBJ Search entry -> the run-row dict used by the rest of the pipeline (ENA-like column names)."""
    prop = entry.get("properties") if isinstance(entry.get("properties"), dict) else {}
    flat = {**prop, **entry}
    run = _text(_first(flat, "identifier", "accession", "run_accession", "Run"))
    if not run:
        raise DdbjError(f"DDBJ entry without a run accession: keys={sorted(entry)[:8]}")
    organism = flat.get("organism")
    taxid = _first(flat, "taxonomyId", "taxon_id", "taxid", "tax_id", default="")
    if isinstance(organism, dict):
        taxid = taxid or organism.get("identifier", "")
        organism = organism.get("name", "")
    layout = _text(_first(flat, "libraryLayout", "library_layout", "layout"))
    return {
        "run_accession": run,
        "experiment_accession": _xref(flat, "experiment", "sra-experiment", "experiment_accession"),
        "study_accession": _xref(flat, "study", "sra-study", "study_accession"),
        "sample_accession": _xref(flat, "sra-sample", "sample_accession"),
        "secondary_sample_accession": _xref(flat, "sra-sample", "sample_accession"),
        "biosample_accession": _xref(flat, "biosample", "biosample_accession"),
        "bioproject_accession": _xref(flat, "bioproject", "bioproject_accession"),
        "organism": _text(organism) or _text(_first(flat, "scientificName", "scientific_name")),
        "scientific_name": _text(organism) or _text(_first(flat, "scientificName", "scientific_name")),
        "taxid": _text(taxid),
        "library_strategy": _text(_first(flat, "libraryStrategy", "library_strategy")),
        "library_source": _text(_first(flat, "librarySource", "library_source")),
        "library_selection": _text(_first(flat, "librarySelection", "library_selection")),
        "library_layout": layout,
        "instrument_platform": _text(_first(flat, "platform", "instrumentPlatform", "instrument_platform")),
        "sequencing_platform": _text(_first(flat, "platform", "instrumentPlatform", "instrument_platform")),
        "instrument_model": _text(_first(flat, "instrumentModel", "instrument_model", "model")),
        "first_created": _text(_first(flat, "datePublished", "dateCreated", "first_public")),
        "last_update_date": _text(_first(flat, "dateModified", "last_update_date")),
        "release_date": _text(_first(flat, "datePublished", "release_date")),
        "collection_date": _text(_first(flat, "collection_date", "collectionDate")),
        "sample_origin_country": "",              # filled from the BioSample record when looked up
        "fastq_ftp": "", "fastq_md5": "", "fastq_bytes": "",
        "source_database": "DDBJ",
        "ddbj_entry": entry,
    }


def biosample_attributes(entry: dict[str, Any]) -> dict[str, str]:
    """Geography/date/host/source attributes out of a DDBJ BioSample entry (list or dict form)."""
    attrs: dict[str, str] = {}
    raw = entry.get("attributes") or entry.get("properties", {}).get("attributes") or entry.get("Attributes") or []
    if isinstance(raw, dict):
        raw = [{"attribute_name": k, "content": v} for k, v in raw.items()]
    for a in raw if isinstance(raw, list) else []:
        if isinstance(a, dict):
            key = str(_first(a, "attribute_name", "harmonized_name", "name", "attributeName")).lower()
            attrs.setdefault(key, _text(_first(a, "content", "value", "text")))
    out: dict[str, str] = {}
    geo = next((attrs[k] for k in ("geo_loc_name", "country", "geographic location (country and/or sea)") if attrs.get(k)), "")
    out["geo_loc_name"] = geo               # the field the shared geography resolver reads (as ENA's `country`)
    out["country"] = geo
    out["collection_date"] = next((attrs[k] for k in ("collection_date", "collection date") if attrs.get(k)), "")
    out["host"] = attrs.get("host", "")
    out["isolation_source"] = attrs.get("isolation_source", attrs.get("isolation source", ""))
    out["strain"] = attrs.get("strain", "")
    return out


class DdbjClient:
    def __init__(self, options: dict[str, Any] | None = None, http: HttpClient | None = None):
        self.opt = {**DEFAULTS, **(options or {})}
        self.http = http or HttpClient(retries=int(self.opt.get("retries", 3)), min_interval=float(self.opt.get("min_interval", 0.2)),
                                       read_timeout=float(self.opt.get("read_timeout", 120)))
        self.total_reported: int | None = None
        self.incomplete_reason: str = ""

    def _url(self, path: str) -> str:
        return self.opt["base_url"].rstrip("/") + "/" + path.lstrip("/")

    @staticmethod
    def _entries(payload: Any) -> tuple[list[dict[str, Any]], int | None]:
        if isinstance(payload, list):
            return [x for x in payload if isinstance(x, dict)], None
        if not isinstance(payload, dict):
            raise DdbjError(f"unexpected DDBJ response type {type(payload).__name__}")
        total = next((payload[k] for k in _TOTAL_KEYS if isinstance(payload.get(k), (int, float))), None)
        if isinstance(payload.get("pagination"), dict):
            total = payload["pagination"].get("total", total)
        for k in _LIST_KEYS:
            if isinstance(payload.get(k), list):
                return [x for x in payload[k] if isinstance(x, dict)], (int(total) if total is not None else None)
        raise DdbjError(f"unrecognised DDBJ response shape (keys: {sorted(payload)[:10]}); "
                        "adapt adapters.ddbj options or modules/ddbj_client.py")

    def search_runs(self, taxid: int | None = None, name: str = "", max_results: int | None = None) -> Iterator[dict[str, Any]]:
        """Yield normalised run rows for one organism (taxid or name). Pages until exhausted or MAX_HITS is reached."""
        o = self.opt
        params: dict[str, Any] = {}
        if taxid is not None:
            params[o["taxid_param"]] = taxid
        elif name:
            params[o["organism_param"]] = name
        else:
            raise DdbjError("DDBJ search needs an organism name or taxid")
        size, page, seen = int(o["page_size"]), int(o["first_page"]), 0
        while True:
            params.update({o["page_param"]: page, o["page_size_param"]: size})
            try:
                payload = self.http.get_json(self._url(o["run_path"]), params=params)
            except Exception as exc:  # noqa: BLE001 - reported as a failed repository, never an empty success
                raise DdbjError(f"{type(exc).__name__}: {exc}") from exc
            entries, total = self._entries(payload)
            if total is not None:
                self.total_reported = total
            for e in entries:
                yield normalize_run(e)
                seen += 1
                if max_results and seen >= max_results:
                    return
            if not entries or len(entries) < size:
                break
            page += 1
            if seen >= MAX_HITS:
                break
        if seen >= MAX_HITS or (self.total_reported is not None and self.total_reported > seen):
            self.incomplete_reason = (f"DDBJ Search returned {seen} of {self.total_reported if self.total_reported is not None else 'an unknown number of'} "
                                      f"matching runs (service limit {MAX_HITS} per query); narrow the query or rely on ENA/NCBI_SRA for the rest")

    def run(self, accession: str) -> dict[str, Any] | None:
        """One run entry by accession. None = the service answered 'no such entry' (HTTP 404); any other failure raises
        DdbjError, so an unreachable or blocked service is never read as 'not found'."""
        import requests
        try:
            payload = self.http.get_json(self._url(self.opt["run_path"].rstrip("/") + "/" + accession))
        except requests.HTTPError as exc:
            if exc.response is not None and exc.response.status_code == 404:
                return None
            raise DdbjError(f"run {accession}: {type(exc).__name__}: {exc}") from exc
        except Exception as exc:  # noqa: BLE001
            raise DdbjError(f"run {accession}: {type(exc).__name__}: {exc}") from exc
        if isinstance(payload, list):
            payload = payload[0] if payload else None
        if not isinstance(payload, dict) or not payload:
            return None
        row = normalize_run(payload)
        if row["run_accession"] != accession:
            raise DdbjError(f"DDBJ returned {row['run_accession']} when {accession} was requested")
        return row

    def biosample(self, accession: str) -> dict[str, str]:
        try:
            payload = self.http.get_json(self._url(self.opt["biosample_path"].format(accession=accession)))
        except Exception as exc:  # noqa: BLE001
            raise DdbjError(f"BioSample {accession}: {type(exc).__name__}: {exc}") from exc
        return biosample_attributes(payload if isinstance(payload, dict) else {})

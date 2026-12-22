"""DDBJ Search client for DRA/SRA run metadata.

STATUS: partly verified against the live service from a workstation (2026-12-22); see docs/DDBJ_VALIDATION.md.
Live findings this client is built on:

* ``/entries/sra-run/`` entries carry almost no metadata (organism, platform, country, date are null/empty) and the
  run endpoint's ``organism``/``geoLocName``/``libraryStrategy`` filters return 0 for every value. It cannot be searched by taxon.
* ``/entries/biosample/`` is searchable: ``organism=<numeric taxid>`` (names are rejected with HTTP 422) and ``geoLocName=<country>``.
  A BioSample lists its linked experiments/runs in ``dbXrefs``.
* ``/entries/sra-experiment/<accession>`` holds library strategy/source/selection/layout, platform and instrument; it is not searchable
  by organism, so it is fetched per linked experiment.
* ``page * perPage`` is capped by the service; deeper results need the ``cursor`` token.

So discovery goes BioSample (taxon, country) -> experiment (library, platform) -> runs. A query that reaches ``MAX_HITS`` BioSamples, a
BioSample whose cross-reference list is truncated, or an experiment that cannot be fetched is reported as *incomplete*; a failure raises
``DdbjError`` and is never turned into an empty result.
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
    "search_path": "/entries/biosample/",
    "experiment_path": "/entries/sra-experiment/",
    "organism_param": "organism",              # numeric NCBI taxid only (live: names give HTTP 422)
    "country_param": "geoLocName",
    "cursor_param": "cursor",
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
    """Organism/geography/date/host/source fields of a DDBJ BioSample entry.

    Live shape: top-level ``organism{identifier,name}``, ``geoLocName``, ``collectionDate``, ``host``, ``strain``, ``isolate`` (null when
    the submitter gave none) plus ``properties.BioSample.Attributes.Attribute`` (list of {attribute_name, content}). Both are read; the
    top-level value wins, the free attributes fill gaps. Older flat ``attributes`` lists are still understood."""
    prop = entry.get("properties") if isinstance(entry.get("properties"), dict) else {}
    bs = prop.get("BioSample") if isinstance(prop.get("BioSample"), dict) else {}
    raw = (entry.get("attributes") or prop.get("attributes") or entry.get("Attributes")
           or (bs.get("Attributes") or {}).get("Attribute") or [])
    if isinstance(raw, dict):
        raw = raw.get("Attribute", raw)
        raw = [raw] if "attribute_name" in raw else [{"attribute_name": k, "content": v} for k, v in raw.items()]
    attrs: dict[str, str] = {}
    for a in raw if isinstance(raw, list) else []:
        if isinstance(a, dict):
            key = str(_first(a, "attribute_name", "harmonized_name", "name", "attributeName")).lower()
            attrs.setdefault(key, _text(_first(a, "content", "value", "text")))
    out: dict[str, str] = {}
    geo = _text(entry.get("geoLocName")) or next(
        (attrs[k] for k in ("geo_loc_name", "country", "geographic location (country and/or sea)") if attrs.get(k)), "")
    out["geo_loc_name"] = geo               # the field the shared geography resolver reads (as ENA's `country`)
    out["country"] = geo
    out["collection_date"] = _text(entry.get("collectionDate")) or next(
        (attrs[k] for k in ("collection_date", "collection date") if attrs.get(k)), "")
    out["host"] = _text(entry.get("host")) or attrs.get("host", "")
    out["isolation_source"] = attrs.get("isolation_source", attrs.get("isolation source", ""))
    out["strain"] = _text(entry.get("strain")) or attrs.get("strain", "")
    org = entry.get("organism")
    if isinstance(org, dict) and org.get("name"):
        out["organism"] = out["scientific_name"] = str(org["name"])
        out["taxid"] = str(org.get("identifier", ""))
    return out


def _xrefs(entry: dict[str, Any], kind: str) -> list[str]:
    return [str(x["identifier"]) for x in entry.get("dbXrefs", []) or []
            if isinstance(x, dict) and x.get("type") == kind and x.get("identifier")]


def _xref_truncated(entry: dict[str, Any], kind: str) -> bool:
    """True when DDBJ says there are more cross-references of this type than were returned."""
    counts = entry.get("dbXrefsCount")
    return isinstance(counts, dict) and int(counts.get(kind, 0) or 0) > len(_xrefs(entry, kind))


def experiment_fields(entry: dict[str, Any]) -> dict[str, str]:
    """Library and platform fields of a DDBJ sra-experiment entry (top-level, with the EXPERIMENT_SET XML-as-JSON as fallback)."""
    exp = ((entry.get("properties") or {}).get("EXPERIMENT_SET") or {}).get("EXPERIMENT") or {}
    desc = (exp.get("DESIGN") or {}).get("LIBRARY_DESCRIPTOR") or {}
    plat = exp.get("PLATFORM") or {}
    platform = next(iter(plat), "") if isinstance(plat, dict) else ""
    model = (plat.get(platform) or {}).get("INSTRUMENT_MODEL", "") if platform else ""
    layout = desc.get("LIBRARY_LAYOUT")
    layout = next(iter(layout), "") if isinstance(layout, dict) else _text(layout)
    f = {
        "library_strategy": _text(entry.get("libraryStrategy")) or _text(desc.get("LIBRARY_STRATEGY")),
        "library_source": _text(entry.get("librarySource")) or _text(desc.get("LIBRARY_SOURCE")),
        "library_selection": _text(entry.get("librarySelection")) or _text(desc.get("LIBRARY_SELECTION")),
        "library_layout": _text(entry.get("libraryLayout")) or layout,
        "instrument_platform": _text(entry.get("platform")) or platform,
        "instrument_model": _text(entry.get("instrumentModel")) or _text(model),
    }
    f["sequencing_platform"] = f["instrument_platform"]
    return f


class DdbjClient:
    def __init__(self, options: dict[str, Any] | None = None, http: HttpClient | None = None):
        self.opt = {**DEFAULTS, **(options or {})}
        self.http = http or HttpClient(retries=int(self.opt.get("retries", 3)), min_interval=float(self.opt.get("min_interval", 0.2)),
                                       read_timeout=float(self.opt.get("read_timeout", 120)))
        self.total_reported: int | None = None
        self.incomplete_reason: str = ""
        self.notes: list[str] = []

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

    def _get(self, path: str, params: dict[str, Any] | None = None) -> Any:
        try:
            return self.http.get_json(self._url(path), params=params)
        except Exception as exc:  # noqa: BLE001 - reported as a failed repository, never an empty success
            raise DdbjError(f"{type(exc).__name__}: {exc}") from exc

    def _search_biosamples(self, taxid: int, country: str, limit: int | None) -> Iterator[dict[str, Any]]:
        o = self.opt
        size = int(o["page_size"])
        params: dict[str, Any] = {o["organism_param"]: taxid, o["page_size_param"]: size}
        if country:
            params[o["country_param"]] = country
        seen = 0
        while True:
            payload = self._get(o["search_path"], params)
            entries, total = self._entries(payload)
            if total is not None and o["cursor_param"] not in params:      # first page of this query only
                self.total_reported = (self.total_reported or 0) + total
            for e in entries:
                yield e
                seen += 1
                if limit and seen >= limit:
                    return
            pag = payload.get("pagination") if isinstance(payload, dict) else None
            cursor = pag.get("nextCursor") if isinstance(pag, dict) and pag.get("hasNext") else None
            if not entries or not cursor:
                break
            if seen >= MAX_HITS:
                self.incomplete_reason = self.incomplete_reason or (
                    f"DDBJ BioSample search for taxid {taxid}{' / ' + country if country else ''} stopped at {seen} of "
                    f"{total if total is not None else 'an unknown number of'} BioSamples (limit {MAX_HITS} per query); narrow by country")
                break
            params = {o["cursor_param"]: cursor, o["page_size_param"]: size}     # cursor-only request, as verified live

    def search_runs(self, taxid: int | None = None, name: str = "", max_results: int | None = None,
                    countries: list[str] | None = None) -> Iterator[dict[str, Any]]:
        """Yield normalised run rows for one taxon: BioSamples (taxid [+ country]) -> linked experiments -> runs.

        ``countries`` becomes one server-side ``geoLocName`` query each (text match). BioSamples with no geography are therefore not
        returned for a country search; that is stated in ``self.notes``. ``name`` alone cannot be searched (DDBJ accepts only numeric
        taxids here): that raises DdbjError instead of falling back to a text search that would silently miss runs."""
        if taxid is None:
            raise DdbjError("DDBJ search needs a numeric NCBI taxid (organism names are rejected by the service); "
                            f"resolve '{name}' to a taxid first" if name else "DDBJ search needs a numeric NCBI taxid")
        self.notes = []
        if countries:
            self.notes.append("DDBJ was searched per country by BioSample geoLocName; BioSamples without a geographic location are not returned")
        yielded, no_reads, failed_exp = 0, 0, []
        seen_runs: set[str] = set()
        for country in (countries or [""]):
            for bs in self._search_biosamples(int(taxid), country, None):
                if _xref_truncated(bs, "sra-experiment") or _xref_truncated(bs, "sra-run"):
                    self.incomplete_reason = self.incomplete_reason or (
                        f"BioSample {bs.get('identifier')} has more experiment/run cross-references than DDBJ returned")
                exps = _xrefs(bs, "sra-experiment")
                if not exps:
                    no_reads += 1
                    continue
                bsf = biosample_attributes(bs)
                for ex in exps:
                    try:
                        entry = self._get(self.opt["experiment_path"].rstrip("/") + "/" + ex, {"includeProperties": "true"})
                    except DdbjError as exc:
                        failed_exp.append(f"{ex}: {exc}"[:200])
                        continue
                    if not isinstance(entry, dict):
                        failed_exp.append(f"{ex}: unexpected response")
                        continue
                    if _xref_truncated(entry, "sra-run"):
                        self.incomplete_reason = self.incomplete_reason or f"experiment {ex} has more run cross-references than DDBJ returned"
                    ef = experiment_fields(entry)
                    for run in _xrefs(entry, "sra-run"):
                        if run in seen_runs:
                            continue
                        seen_runs.add(run)
                        row = normalize_run({
                            "identifier": run, "type": "sra-run", "datePublished": entry.get("datePublished"),
                            "dateModified": entry.get("dateModified"), "organism": bs.get("organism"),
                            "collectionDate": bs.get("collectionDate"),
                            "dbXrefs": entry.get("dbXrefs", []) + [{"identifier": ex, "type": "sra-experiment"}],
                        })
                        row.update({k: v for k, v in ef.items() if v})
                        row.update({k: v for k, v in bsf.items() if v})
                        row["ddbj_entry"] = {"biosample": bs.get("identifier"), "experiment": ex}
                        yield row
                        yielded += 1
                        if max_results and yielded >= max_results:
                            self._finish(no_reads, failed_exp)
                            return
        self._finish(no_reads, failed_exp)

    def _finish(self, no_reads: int, failed_exp: list[str]) -> None:
        if no_reads:
            self.notes.append(f"{no_reads} matching BioSamples have no linked sequencing run (assemblies/other data only)")
        if failed_exp:
            self.incomplete_reason = self.incomplete_reason or (
                f"{len(failed_exp)} experiment records could not be fetched, so their runs are missing (first: {failed_exp[0]})")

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
            payload = self.http.get_json(self._url(self.opt["biosample_path"].format(accession=accession)),
                                         params={"includeProperties": "true"})
        except Exception as exc:  # noqa: BLE001
            raise DdbjError(f"BioSample {accession}: {type(exc).__name__}: {exc}") from exc
        return biosample_attributes(payload if isinstance(payload, dict) else {})

    def experiment(self, accession: str) -> dict[str, str]:
        try:
            payload = self.http.get_json(self._url(self.opt["experiment_path"].rstrip("/") + "/" + accession),
                                         params={"includeProperties": "true"})
        except Exception as exc:  # noqa: BLE001
            raise DdbjError(f"experiment {accession}: {type(exc).__name__}: {exc}") from exc
        return experiment_fields(payload if isinstance(payload, dict) else {})

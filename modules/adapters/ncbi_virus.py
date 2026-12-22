"""NCBI Virus adapter (NCBI Datasets v2 /virus endpoints): viral genome sequences with sample geography."""

from __future__ import annotations

import gzip
import logging
import time
import shutil
import zipfile
from pathlib import Path
from typing import Any, Iterator

import requests

from ..geography import CONTINENTS, countries_for_continent
from .base import LOCAL, REMOTE, TRUST_REMOTE, RepositoryAdapter, SearchQuery, passes_local_filters, set_country
from .http import HttpClient, md5_file
from .schema import StandardRecord
from .validate import validate_fasta

log = logging.getLogger("UniversalRetrieval")
BASE = "https://api.ncbi.nlm.nih.gov/datasets/v2"
VIRUSES = 10239


class ServerTimeout(RuntimeError):
    def __init__(self, status: int, elapsed: float):
        super().__init__(f"HTTP {status} after {elapsed:.0f}s")
        self.status = status


class NcbiVirusAdapter(RepositoryAdapter):
    name = "ncbi_virus"
    supported_data_types = ("genome", "assembly", "metadata")
    terms_url = "https://www.ncbi.nlm.nih.gov/home/about/policies/"
    capabilities = {
        "organism": REMOTE, "geography": REMOTE, "refseq_only": REMOTE,
        "collection_date": LOCAL, "submission_date": LOCAL, "last_updated": LOCAL, "host": LOCAL,
        "isolation_source": "unsupported", "genome_length": LOCAL, "platform": "unsupported",
        "assembly_level": "unsupported",
    }

    def __init__(self, options=None, email="", http: HttpClient | None = None):
        super().__init__(options, email)
        self.http = http or HttpClient(min_interval=0.1 if self.options.get("api_key") else 0.35)
        if self.options.get("api_key"):
            self.http.session.headers["api-key"] = self.options["api_key"]

    def viral_taxa(self, q: SearchQuery) -> list[str]:
        taxa = [str(t) for t in q.taxids] + list(q.names)
        if not taxa:
            return []
        nodes = self.http.get_json(f"{BASE}/taxonomy/taxon/{requests.utils.quote(','.join(taxa), safe=',')}")
        keep = []
        for node in nodes.get("taxonomy_nodes", []):
            tax = node.get("taxonomy", {})
            if VIRUSES in tax.get("lineage", []) or tax.get("tax_id") == VIRUSES:
                keep.append(str(tax["tax_id"]))
            else:
                log.info("ncbi_virus: %s is not a virus taxon; skipped for this repository", tax.get("organism_name") or node.get("query"))
        return keep

    @staticmethod
    def _geo_terms(countries: list[str] | None) -> list[str | None]:
        """Collapse a fully covered continent into one request; otherwise one request per country."""
        if countries is None:
            return [None]
        remaining, terms = set(countries), []
        for continent in CONTINENTS:
            members = set(countries_for_continent(continent))
            if members and members <= remaining:
                terms.append(continent)
                remaining -= members
        return terms + sorted(remaining)

    def search(self, query: SearchQuery) -> Iterator[StandardRecord]:
        if not set(query.data_types) & {"genome", "assembly", "metadata"}:
            return
        taxa = self.viral_taxa(query)
        if not taxa:
            if not (query.names or query.taxids) and query.all_organisms:
                taxa = [str(VIRUSES)]
            else:
                return
        params_base: dict[str, Any] = {"page_size": 1000}
        if query.refseq_only:
            params_base["filter.refseq_only"] = "true"
        if "assembly" not in query.data_types and "metadata" not in query.data_types:
            params_base["filter.complete_only"] = "true"
        seen: set[str] = set()
        yielded = 0
        skip = {k for k, v in self.capabilities.items() if v == REMOTE and k in TRUST_REMOTE}
        taxon_path = f"{BASE}/virus/taxon/{','.join(taxa)}/dataset_report"
        geo_terms = self._geo_terms(query.countries)
        degraded = False
        i = 0
        while i < len(geo_terms):
            geo = geo_terms[i]
            i += 1
            params = dict(params_base, **({"filter.geo_location": geo} if geo else {}))
            if degraded:
                params = {k: v for k, v in params.items() if k not in self.HEAVY_FILTERS}
            token = None
            while True:
                page = dict(params, **({"page_token": token} if token else {}))
                try:
                    payload = self._page(taxon_path, page)
                except ServerTimeout as exc:
                    if degraded or not (set(page) & self.HEAVY_FILTERS):
                        raise
                    # Deterministic server-side query timeout (not a transient fault): repeat the request without the
                    # filters that make it expensive. Geography / completeness are then enforced locally, so the
                    # result is the same set, only slower to scan.
                    dropped = sorted(set(page) & self.HEAVY_FILTERS)
                    self.notes.append(
                        f"NCBI Virus timed out (HTTP {exc.status}) with {dropped}; fell back to the unfiltered taxon query "
                        "and applied these filters locally (slower: more records are scanned).")
                    log.warning("ncbi_virus: %s", self.notes[-1])
                    degraded = True
                    geo_terms, i = [None], len(geo_terms)         # one unfiltered pass covers every country term
                    params = {k: v for k, v in params_base.items() if k not in self.HEAVY_FILTERS}
                    token = None
                    continue
                for report in payload.get("reports", []):
                    rec = self.to_record(report)
                    if rec.accession in seen:
                        continue
                    seen.add(rec.accession)
                    if rec.data_type not in query.data_types and "metadata" not in query.data_types:
                        continue
                    if not passes_local_filters(rec, query, skip=skip):
                        continue
                    yield rec
                    yielded += 1
                    if query.max_results and yielded >= query.max_results:
                        return
                token = payload.get("next_page_token")
                if not token:
                    break
            if degraded:
                break

    HEAVY_FILTERS = frozenset({"filter.geo_location", "filter.complete_only", "filter.host"})

    def _page(self, url: str, params: dict[str, Any]) -> dict[str, Any]:
        """GET one page. A 5xx that survives two attempts after a long wait is the API's ~20 s query limit."""
        started = time.monotonic()
        try:
            return self.http.request("GET", url, params=params, retries=1).json()
        except requests.HTTPError as exc:
            status = exc.response.status_code if exc.response is not None else 0
            if (status >= 500 or "HTTP 5" in str(exc)) and set(params) & self.HEAVY_FILTERS:
                raise ServerTimeout(status or 500, time.monotonic() - started) from exc
            raise

    @staticmethod
    def to_record(report: dict[str, Any]) -> StandardRecord:
        acc = report.get("accession", "")
        virus = report.get("virus", {}) or {}
        isolate = report.get("isolate", {}) or {}
        loc = report.get("location", {}) or {}
        rec = StandardRecord(
            repository="NCBI_Virus",
            accession=acc,
            data_type="genome" if report.get("completeness") == "COMPLETE" else "assembly",
            sample_id=isolate.get("name", ""),
            bioproject_accession=";".join(report.get("bioprojects", []) or []),
            biosample_accession=(report.get("biosample") or [""])[0] if isinstance(report.get("biosample"), list) else (report.get("biosample") or ""),
            sra_accession=";".join(report.get("sra_accessions", []) or []),
            genbank_accession=acc,
            pathogen=virus.get("organism_name", ""),
            taxid=str(virus.get("tax_id", "")),
            host=(report.get("host", {}) or {}).get("organism_name", ""),
            isolation_source=report.get("isolation_source", "") or isolate.get("source", ""),
            collection_date=isolate.get("collection_date", ""),
            release_date=(report.get("release_date") or "")[:10],
            submission_date=(report.get("release_date") or "")[:10],
            last_updated=(report.get("update_date") or "")[:10],
            assembly_level=report.get("completeness", "").title(),
            genome_length=report.get("length"),
            refseq_category="RefSeq" if report.get("source_database") == "RefSeq" else "",
            file_url=f"{BASE}/virus/accession/{acc}/genome/download",
            data_use_terms="NCBI public data (see NCBI policies)",
            raw_metadata=report,
        )
        set_country(rec, loc.get("geographic_location"))
        return rec

    def download(self, record: StandardRecord, dest_dir: Path) -> StandardRecord:
        dest_dir = Path(dest_dir)
        final = dest_dir / f"{record.accession}.fna.gz"
        try:
            if not (final.exists() and validate_fasta(final)["valid"]):
                zpath = dest_dir / f"{record.accession}.zip"
                self.http.download(record.file_url, zpath, params={"include_sequence": "GENOME"})
                with zipfile.ZipFile(zpath) as zf:
                    members = [m for m in zf.namelist() if m.endswith((".fna", ".fa", ".fasta"))]
                    if not members:
                        raise OSError("No FASTA in archive")
                    tmp = final.with_name(final.name + ".part")
                    with zf.open(members[0]) as src, gzip.open(tmp, "wb") as out:
                        shutil.copyfileobj(src, out)
                result = validate_fasta(tmp)
                if not result["valid"] or (record.genome_length and result["total_length"] != record.genome_length):
                    tmp.rename(tmp.with_name(tmp.name + ".invalid"))
                    raise OSError(f"Validation failed: {result['error'] or 'length mismatch ' + str(result['total_length'])}")
                tmp.replace(final)
                zpath.unlink(missing_ok=True)
            record.file_path, record.file_size = str(final), final.stat().st_size
            record.checksum, record.download_status = "md5:" + md5_file(final), "DOWNLOADED"
        except (OSError, requests.RequestException, zipfile.BadZipFile) as exc:
            record.download_status = f"FAILED: {type(exc).__name__}: {exc}"[:300]
            log.error("NCBI Virus download failed for %s: %s", record.accession, exc)
        return record

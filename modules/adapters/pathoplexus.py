"""Pathoplexus adapter (LAPIS API). Open data only unless include_restricted is set; restricted data is never downloaded."""

from __future__ import annotations

import gzip
import logging
from pathlib import Path
from typing import Any, Iterator

import requests
import yaml

from ..geography import _convert_country
from .base import LOCAL, REMOTE, TRUST_REMOTE, RepositoryAdapter, SearchQuery, passes_local_filters, set_country
from .http import HttpClient, md5_file
from .schema import StandardRecord
from .validate import validate_fasta

log = logging.getLogger("UniversalRetrieval")
LAPIS = "https://lapis.pathoplexus.org"
REGISTRY = Path(__file__).resolve().parent / "data" / "pathoplexus_organisms.yaml"
FIELDS = [
    "accessionVersion", "accession", "insdcAccessionBase", "insdcRawReadsAccession", "bioprojectAccession",
    "biosampleAccession", "gcaAccession", "geoLocCountry", "sampleCollectionDate", "submittedDate", "releasedDate",
    "ncbiUpdateDate", "hostNameScientific", "hostNameCommon", "sampleType", "anatomicalMaterial", "length",
    "completeness", "totalUnknownNucs", "sequencingInstrument", "sequencingAssayType", "sequencingLibrarySource",
    "sequencingLibrarySelection", "dataUseTerms", "dataUseTermsUrl", "ncbiVirusName", "ncbiVirusTaxId", "lineage",
    "clade", "specimenCollectorSampleId", "versionStatus",
]


class PathoplexusAdapter(RepositoryAdapter):
    name = "pathoplexus"
    supported_data_types = ("genome", "assembly", "metadata")
    terms_url = "https://pathoplexus.org/about/terms-of-use/data-use-terms"
    capabilities = {
        "organism": REMOTE, "geography": REMOTE, "collection_date": REMOTE, "submission_date": REMOTE,
        "genome_length": REMOTE, "completeness": REMOTE, "host": LOCAL, "isolation_source": LOCAL,
        "platform": LOCAL, "last_updated": LOCAL, "assembly_level": "unsupported", "refseq_only": "unsupported",
    }

    def __init__(self, options=None, email="", http: HttpClient | None = None, registry: dict | None = None):
        super().__init__(options, email)
        self.http = http or HttpClient(min_interval=0.2)
        self.registry = registry if registry is not None else yaml.safe_load(open(REGISTRY))["organisms"]
        self._fields: dict[str, set[str]] = {}
        self.local_fallback: set[str] = set()

    def fields_for(self, slug: str) -> set[str]:
        """Metadata fields this organism's schema actually has (they differ between Pathoplexus organisms)."""
        if slug not in self._fields:
            rows = self.http.request("POST", f"{LAPIS}/{slug}/sample/details", json={"limit": 1}).json()["data"]
            self._fields[slug] = set(rows[0]) if rows else set(FIELDS)
        return self._fields[slug]

    # --------------------------------------------------------------- organisms
    def resolve_organisms(self, q: SearchQuery) -> list[str]:
        explicit = self.options.get("organisms")
        if explicit:
            return list(explicit)
        if q.all_organisms and not (q.taxids or q.names):
            return list(self.registry)
        found: list[str] = []
        for slug, entry in self.registry.items():
            tax = {int(t) for t in entry.get("taxids", [])}
            labels = [slug.replace("-", " ")] + [a.casefold() for a in entry.get("aliases", [])]
            if tax & set(q.taxids) or any(n.casefold() in labels or any(n.casefold() == l for l in labels) for n in q.names):
                found.append(slug)
        return found

    # ------------------------------------------------------------------ search
    def _countries_in_repo(self, slug: str, q: SearchQuery) -> list[str] | None:
        """Exact Pathoplexus spellings for the user's countries (None = global)."""
        if q.countries is None:
            return None
        wanted = set(q.countries)
        data = self.http.request("POST", f"{LAPIS}/{slug}/sample/aggregated", json={"fields": ["geoLocCountry"]}).json()["data"]
        out = []
        for row in data:
            raw = row.get("geoLocCountry")
            if raw and (_convert_country(raw)[0] in wanted):
                out.append(raw)
        return out

    def _filter_body(self, slug: str, q: SearchQuery) -> dict[str, Any] | None:
        body: dict[str, Any] = {}
        countries = self._countries_in_repo(slug, q)
        if countries is not None:
            if not countries:
                return None  # no record in this organism from the selected countries
            body["geoLocCountry"] = countries
        body["versionStatus"] = "LATEST_VERSION"   # superseded versions are never listed as separate genomes
        if not q.include_restricted:
            body["dataUseTerms"] = "OPEN"
        # collection dates are partial-aware ranges: overlap with [start, end]
        if q.collection_start:
            body["sampleCollectionDateRangeUpperFrom"] = str(q.collection_start)[:10]
        if q.collection_end:
            body["sampleCollectionDateRangeLowerTo"] = str(q.collection_end)[:10]
        if q.submission_start:
            body["releasedAtTimestampFrom"] = _epoch(q.submission_start)
        if q.submission_end:
            body["releasedAtTimestampTo"] = _epoch(q.submission_end, end=True)
        if q.min_genome_length is not None:
            body["lengthFrom"] = int(q.min_genome_length)
        if q.max_genome_length is not None:
            body["lengthTo"] = int(q.max_genome_length)
        if q.min_completeness is not None:
            body["completenessFrom"] = float(q.min_completeness)
        have = self.fields_for(slug)
        base = {"sampleCollectionDateRangeUpperFrom": "sampleCollectionDateRangeUpper",
                "sampleCollectionDateRangeLowerTo": "sampleCollectionDateRangeLower", "lengthFrom": "length",
                "lengthTo": "length", "completenessFrom": "completeness", "geoLocCountry": "geoLocCountry"}
        for key, field in base.items():
            if key in body and field not in have:
                log.warning("Pathoplexus %s has no field %s; that filter is applied locally instead", slug, field)
                del body[key]
                self.local_fallback.add(slug)
        return body

    def search(self, query: SearchQuery) -> Iterator[StandardRecord]:
        if not set(query.data_types) & {"genome", "assembly", "metadata"}:
            return
        slugs = self.resolve_organisms(query)
        if not slugs:
            log.warning("Pathoplexus: none of the requested organisms is hosted there (registry: %s)", ", ".join(self.registry))
            return
        yielded, page = 0, 1000
        skip = {k for k, v in self.capabilities.items() if v == REMOTE and k in TRUST_REMOTE}
        for slug in slugs:
            body = self._filter_body(slug, query)
            if body is None:
                continue
            offset = 0
            while True:
                payload = dict(body, fields=[f for f in FIELDS if f in self.fields_for(slug)], limit=page, offset=offset, orderBy=["accessionVersion"])
                rows = self.http.request("POST", f"{LAPIS}/{slug}/sample/details", json=payload).json()["data"]
                for row in rows:
                    rec = self.to_record(row, slug)
                    if not passes_local_filters(rec, query, skip=skip):
                        continue
                    yield rec
                    yielded += 1
                    if query.max_results and yielded >= query.max_results:
                        return
                if len(rows) < page:
                    break
                offset += page

    @staticmethod
    def to_record(row: dict[str, Any], slug: str) -> StandardRecord:
        rec = StandardRecord(
            repository="Pathoplexus",
            accession=row.get("accessionVersion", ""),
            data_type="genome",
            sample_id=row.get("specimenCollectorSampleId") or "",
            biosample_accession=row.get("biosampleAccession") or "",
            bioproject_accession=row.get("bioprojectAccession") or "",
            sra_accession=row.get("insdcRawReadsAccession") or "",
            assembly_accession=row.get("gcaAccession") or "",
            genbank_accession=row.get("insdcAccessionBase") or "",
            pathogen=row.get("ncbiVirusName") or slug,
            taxid=str(row.get("ncbiVirusTaxId") or ""),
            host=row.get("hostNameScientific") or row.get("hostNameCommon") or "",
            isolation_source=row.get("anatomicalMaterial") or "",
            sample_type=row.get("sampleType") or "",
            collection_date=row.get("sampleCollectionDate") or "",
            submission_date=row.get("submittedDate") or "",
            release_date=row.get("releasedDate") or "",
            last_updated=row.get("ncbiUpdateDate") or "",
            sequencing_platform=row.get("sequencingInstrument") or "",
            instrument_model=row.get("sequencingInstrument") or "",
            library_strategy=row.get("sequencingAssayType") or "",
            library_source=row.get("sequencingLibrarySource") or "",
            library_selection=row.get("sequencingLibrarySelection") or "",
            genome_length=row.get("length"),
            completeness=row.get("completeness"),
            file_url=f"{LAPIS}/{slug}/sample/unalignedNucleotideSequences",
            data_use_terms=f"{row.get('dataUseTerms', '')} {row.get('dataUseTermsUrl') or ''}".strip(),
            raw_metadata=dict(row, _pathoplexus_organism=slug),
        )
        if row.get("length"):
            rec.ambiguous_fraction = (row.get("totalUnknownNucs") or 0) / row["length"]
        set_country(rec, row.get("geoLocCountry"))
        return rec

    # ---------------------------------------------------------------- download
    def download(self, record: StandardRecord, dest_dir: Path) -> StandardRecord:
        if not record.data_use_terms.startswith("OPEN") and not self.options.get("include_restricted"):
            record.download_status = "SKIPPED_RESTRICTED_DATA_USE_TERMS"
            return record
        dest_dir = Path(dest_dir)
        dest_dir.mkdir(parents=True, exist_ok=True)
        final = dest_dir / f"{record.accession}.fasta.gz"
        try:
            if not (final.exists() and validate_fasta(final)["valid"]):
                r = self.http.request("POST", record.file_url, json={"accessionVersion": [record.accession]})
                tmp = final.with_name(final.name + ".part")
                with gzip.open(tmp, "wb") as out:
                    out.write(r.content)
                result = validate_fasta(tmp)
                if not result["valid"]:
                    tmp.rename(tmp.with_name(tmp.name + ".invalid"))
                    raise OSError(f"Invalid FASTA: {result['error']}")
                if record.genome_length and not _multi_segment(record) and result["total_length"] != record.genome_length:
                    tmp.rename(tmp.with_name(tmp.name + ".invalid"))
                    raise OSError(f"Length mismatch: file {result['total_length']} vs metadata {record.genome_length}")
                tmp.replace(final)
            record.file_path, record.file_size = str(final), final.stat().st_size
            record.checksum, record.download_status = "md5:" + md5_file(final), "DOWNLOADED"
        except (OSError, requests.RequestException) as exc:
            record.download_status = f"FAILED: {type(exc).__name__}: {exc}"[:300]
            log.error("Pathoplexus download failed for %s: %s", record.accession, exc)
        return record


def _multi_segment(record: StandardRecord) -> bool:
    return record.raw_metadata.get("_pathoplexus_organism") in {"cchf"}


def _epoch(value: Any, end: bool = False) -> int:
    from datetime import datetime, timezone
    text = str(value)[:10]
    dt = datetime.strptime(text, "%Y-%m-%d").replace(tzinfo=timezone.utc)
    return int(dt.timestamp()) + (86399 if end else 0)

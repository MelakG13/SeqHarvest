"""NCBI Datasets v2 adapter: genome assemblies (GenBank / RefSeq). No API key required; one raises the rate limit."""

from __future__ import annotations

import gzip
import logging
import shutil
import zipfile
from pathlib import Path
from typing import Any, Iterator

import requests

from .base import LOCAL, REMOTE, TRUST_REMOTE, RepositoryAdapter, SearchQuery, passes_local_filters, set_country
from .http import HttpClient, md5_file
from .schema import StandardRecord
from .validate import validate_fasta

log = logging.getLogger("UniversalRetrieval")
BASE = "https://api.ncbi.nlm.nih.gov/datasets/v2"
GENOME_LEVELS = {"complete genome", "chromosome"}


class NcbiDatasetsAdapter(RepositoryAdapter):
    name = "ncbi_datasets"
    supported_data_types = ("genome", "assembly", "metadata")
    terms_url = "https://www.ncbi.nlm.nih.gov/home/about/policies/"
    capabilities = {
        "organism": REMOTE, "assembly_level": REMOTE, "refseq_only": REMOTE, "reference_only": REMOTE,
        "submission_date": REMOTE,  # NCBI release date
        "geography": LOCAL, "collection_date": LOCAL, "host": LOCAL, "isolation_source": LOCAL,
        "genome_length": LOCAL, "platform": LOCAL, "last_updated": LOCAL,
    }

    def __init__(self, options=None, email="", http: HttpClient | None = None):
        super().__init__(options, email)
        key = self.options.get("api_key", "")
        self.api_key = key
        interval = 0.1 if key else 0.35
        self.http = http or HttpClient(min_interval=interval)
        if key:
            self.http.session.headers["api-key"] = key

    # ---------------------------------------------------------------- search
    def _taxa(self, q: SearchQuery) -> list[str]:
        taxa = [str(t) for t in q.taxids] + list(q.names)
        if not taxa:
            raise ValueError(
                "ncbi_datasets needs organism.names or organism.taxids (use a high-level TaxID such as 2 for "
                "Bacteria or 10239 for Viruses to retrieve broad groups)."
            )
        return taxa

    def _params(self, q: SearchQuery) -> dict[str, Any]:
        params: dict[str, Any] = {"page_size": 1000}
        if q.refseq_only:
            params["filters.assembly_source"] = "refseq"
        levels = [l.lower().replace(" ", "_") for l in q.assembly_levels]
        if not levels and "assembly" not in q.data_types and "genome" in q.data_types:
            levels = ["complete_genome", "chromosome"]
        if levels:
            params["filters.assembly_level"] = levels
        if q.reference_only:
            params["filters.reference_only"] = "true"
        if q.submission_start:
            params["filters.first_release_date"] = f"{str(q.submission_start)[:10]}T00:00:00.000Z"
        if q.submission_end:
            params["filters.last_release_date"] = f"{str(q.submission_end)[:10]}T23:59:59.000Z"
        return params

    def search(self, query: SearchQuery) -> Iterator[StandardRecord]:
        if not set(query.data_types) & {"genome", "assembly", "metadata"}:
            return
        taxa = ",".join(self._taxa(query))
        url = f"{BASE}/genome/taxon/{requests.utils.quote(taxa, safe=',')}/dataset_report"
        params = self._params(query)
        token = None
        yielded = 0
        while True:
            page_params = dict(params, **({"page_token": token} if token else {}))
            payload = self.http.request("GET", url, params=page_params).json()
            for report in payload.get("reports", []):
                rec = self.to_record(report)
                if rec.data_type not in query.data_types and "metadata" not in query.data_types:
                    continue
                skip = {k for k, v in self.capabilities.items() if v == REMOTE and k in TRUST_REMOTE}
                if not passes_local_filters(rec, query, skip=skip):
                    continue
                yield rec
                yielded += 1
                if query.max_results and yielded >= query.max_results:
                    return
            token = payload.get("next_page_token")
            if not token:
                return

    @staticmethod
    def to_record(report: dict[str, Any]) -> StandardRecord:
        info = report.get("assembly_info", {}) or {}
        bs = info.get("biosample", {}) or {}
        stats = report.get("assembly_stats", {}) or {}
        attrs = {a.get("name"): a.get("value") for a in bs.get("attributes", []) or []}
        org = report.get("organism", {}) or {}
        level = info.get("assembly_level", "")
        acc = report.get("accession", "")
        rec = StandardRecord(
            repository="NCBI_Datasets",
            accession=acc,
            data_type="genome" if level.lower() in GENOME_LEVELS else "assembly",
            sample_id=next((s.get("value", "") for s in bs.get("sample_ids", []) or [] if s.get("label") == "Sample name"), ""),
            biosample_accession=bs.get("accession", ""),
            bioproject_accession=info.get("bioproject_accession", ""),
            assembly_accession=acc,
            genbank_accession=acc if acc.startswith("GCA_") else (report.get("paired_accession") or ""),
            pathogen=org.get("organism_name", ""),
            taxid=str(org.get("tax_id", "")),
            strain=(org.get("infraspecific_names", {}) or {}).get("strain", "") or attrs.get("strain", "") or "",
            host=bs.get("host") or attrs.get("host", "") or "",
            isolation_source=attrs.get("isolation_source", "") or attrs.get("isolation-source", ""),
            sample_type=attrs.get("sample_type", ""),
            collection_date=bs.get("collection_date") or attrs.get("collection_date", "") or "",
            submission_date=(bs.get("submission_date") or "")[:10],
            release_date=info.get("release_date", ""),
            last_updated=(bs.get("last_updated") or "")[:10],
            sequencing_platform=info.get("sequencing_tech", ""),
            assembly_level=level,
            genome_length=int(stats["total_sequence_length"]) if stats.get("total_sequence_length") else None,
            refseq_category=info.get("refseq_category", ""),
            file_url=f"{BASE}/genome/accession/{acc}/download",
            data_use_terms="NCBI public data (see NCBI policies)",
            raw_metadata=report,
        )
        if stats.get("atgc_count") and stats.get("total_sequence_length"):
            rec.ambiguous_fraction = 1 - int(stats["atgc_count"]) / int(stats["total_sequence_length"])
        set_country(rec, bs.get("geo_loc_name") or attrs.get("geo_loc_name"))
        return rec

    # -------------------------------------------------------------- download
    def download(self, record: StandardRecord, dest_dir: Path) -> StandardRecord:
        dest_dir = Path(dest_dir)
        final = dest_dir / f"{record.accession}.fna.gz"
        try:
            if final.exists() and validate_fasta(final)["valid"]:
                return self._finish(record, final)
            zpath = dest_dir / f"{record.accession}.zip"
            self.http.download(
                record.file_url, zpath,
                params={"include_annotation_type": "GENOME_FASTA", "hydrated": "FULLY_HYDRATED"},
            )
            with zipfile.ZipFile(zpath) as zf:
                members = [m for m in zf.namelist() if m.endswith((".fna", ".fa", ".fasta"))]
                if not members:
                    raise OSError(f"No FASTA in archive for {record.accession}")
                tmp = final.with_name(final.name + ".part")
                with zf.open(members[0]) as src, gzip.open(tmp, "wb") as out:
                    shutil.copyfileobj(src, out)
            result = validate_fasta(tmp)
            if not result["valid"]:
                tmp.rename(tmp.with_name(tmp.name + ".invalid"))
                raise OSError(f"Invalid FASTA for {record.accession}: {result['error']}")
            if record.genome_length and result["total_length"] != record.genome_length:
                tmp.rename(tmp.with_name(tmp.name + ".invalid"))
                raise OSError(
                    f"Length mismatch for {record.accession}: file {result['total_length']} vs metadata {record.genome_length}"
                )
            tmp.replace(final)
            zpath.unlink(missing_ok=True)
            return self._finish(record, final)
        except (OSError, requests.RequestException, zipfile.BadZipFile) as exc:
            record.download_status = f"FAILED: {type(exc).__name__}: {exc}"[:300]
            log.error("Download failed for %s: %s", record.accession, exc)
            return record

    @staticmethod
    def _finish(record: StandardRecord, path: Path) -> StandardRecord:
        record.file_path, record.file_size = str(path), path.stat().st_size
        record.checksum, record.download_status = "md5:" + md5_file(path), "DOWNLOADED"
        return record

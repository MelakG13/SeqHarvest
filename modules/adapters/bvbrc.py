"""BV-BRC adapter (public genomes via the Data API; no authentication needed for public data)."""

from __future__ import annotations

import gzip
import logging
from pathlib import Path
from typing import Any, Iterator
from urllib.parse import quote

import requests

from ..geography import ena_country_terms
from .base import LOCAL, REMOTE, TRUST_REMOTE, RepositoryAdapter, SearchQuery, passes_local_filters, set_country
from .http import HttpClient, md5_file
from .schema import StandardRecord
from .validate import validate_fasta

log = logging.getLogger("UniversalRetrieval")
API = "https://www.bv-brc.org/api"
SELECT = ",".join([
    "genome_id", "genome_name", "taxon_id", "genome_status", "genome_length", "collection_date", "collection_year",
    "isolation_country", "geographic_location", "host_name", "isolation_source", "sample_type", "sequencing_platform",
    "assembly_accession", "genbank_accessions", "biosample_accession", "bioproject_accession", "sra_accession",
    "checkm_completeness", "strain", "date_inserted", "date_modified", "release_date", "public", "contigs",
    "genome_quality", "species", "sequencing_status", "assembly_method",
])


def _q(value: str) -> str:
    """RQL string literal."""
    return '"' + str(value).replace('"', "") + '"'


class BvBrcAdapter(RepositoryAdapter):
    name = "bvbrc"
    supported_data_types = ("genome", "assembly", "metadata")
    terms_url = "https://www.bv-brc.org/docs/system_documentation/data_policy.html"
    capabilities = {
        "organism": REMOTE, "geography": REMOTE, "collection_date": REMOTE, "genome_length": REMOTE,
        "completeness": REMOTE, "host": LOCAL, "isolation_source": LOCAL, "platform": LOCAL,
        "submission_date": LOCAL, "last_updated": LOCAL, "refseq_only": "unsupported",
    }

    def __init__(self, options=None, email="", http: HttpClient | None = None):
        super().__init__(options, email)
        self.http = http or HttpClient(min_interval=0.2)

    # -------------------------------------------------------------- taxonomy
    def resolve_taxids(self, q: SearchQuery) -> list[int]:
        ids = list(q.taxids)
        for name in q.names:
            rows = self.http.get_json(f"{API}/taxonomy/?eq(taxon_name,{quote(_q(name))})&select(taxon_id,taxon_name,taxon_rank)&limit(25)")
            exact = [r for r in rows if r["taxon_name"].casefold() == name.casefold()]
            if not exact:
                log.warning("BV-BRC: taxon name %r not found", name)
                continue
            ids.append(int(exact[0]["taxon_id"]))
        return list(dict.fromkeys(ids))

    def _rql(self, q: SearchQuery, taxids: list[int]) -> str:
        parts = ["eq(public,true)"] if not self.options.get("include_private") else []
        if taxids:
            clause = ",".join(f"eq(taxon_lineage_ids,{t})" for t in taxids)
            parts.append(f"or({clause})" if len(taxids) > 1 else clause)
        if q.countries is not None:
            terms = ena_country_terms(q.countries)
            parts.append("in(isolation_country,(" + ",".join(quote(_q(t)) for t in terms) + "))")
        y0 = (str(q.collection_start)[:4] if q.collection_start else None)
        y1 = (str(q.collection_end)[:4] if q.collection_end else None)
        if y0:
            parts.append(f"ge(collection_year,{int(y0)})")
        if y1:
            parts.append(f"le(collection_year,{int(y1)})")
        if q.min_genome_length is not None:
            parts.append(f"ge(genome_length,{int(q.min_genome_length)})")
        if q.max_genome_length is not None:
            parts.append(f"le(genome_length,{int(q.max_genome_length)})")
        if q.min_completeness is not None:
            parts.append(f"ge(checkm_completeness,{float(q.min_completeness)})")
        return "and(" + ",".join(parts) + ")" if len(parts) > 1 else (parts[0] if parts else "keyword(*)")

    # ----------------------------------------------------------------- search
    def search(self, query: SearchQuery) -> Iterator[StandardRecord]:
        if not set(query.data_types) & {"genome", "assembly", "metadata"}:
            return
        taxids = self.resolve_taxids(query)
        if (query.names or query.taxids) and not taxids:
            return
        if not taxids and not query.all_organisms:
            raise ValueError("bvbrc needs organism.names/taxids, or organism.all_organisms: true")
        rql = self._rql(query, taxids)
        skip = {k for k, v in self.capabilities.items() if v == REMOTE and k in TRUST_REMOTE}
        page, offset, yielded = 1000, 0, 0
        while True:
            url = f"{API}/genome/?{rql}&select({SELECT})&sort(+genome_id)&limit({page},{offset})"
            rows = self.http.request("GET", url, headers={"Accept": "application/json"}).json()
            for row in rows:
                rec = self.to_record(row)
                if rec.data_type not in query.data_types and "metadata" not in query.data_types:
                    continue
                if not passes_local_filters(rec, query, skip=skip):
                    continue
                yield rec
                yielded += 1
                if query.max_results and yielded >= query.max_results:
                    return
            if len(rows) < page:
                return
            offset += page

    @staticmethod
    def to_record(row: dict[str, Any]) -> StandardRecord:
        status = (row.get("genome_status") or "").casefold()
        rec = StandardRecord(
            repository="BV-BRC",
            accession=row.get("genome_id", ""),
            data_type="genome" if status == "complete" else "assembly",
            sample_id=row.get("strain") or row.get("genome_name", ""),
            biosample_accession=row.get("biosample_accession") or "",
            bioproject_accession=row.get("bioproject_accession") or "",
            sra_accession=row.get("sra_accession") or "",
            assembly_accession=row.get("assembly_accession") or "",
            genbank_accession=row.get("genbank_accessions") or "",
            pathogen=row.get("species") or row.get("genome_name", ""),
            taxid=str(row.get("taxon_id", "")),
            strain=row.get("strain") or "",
            host=row.get("host_name") or "",
            isolation_source=row.get("isolation_source") or "",
            sample_type=row.get("sample_type") or "",
            collection_date=row.get("collection_date") or (str(row["collection_year"]) if row.get("collection_year") else ""),
            submission_date=(row.get("date_inserted") or "")[:10],
            release_date=(row.get("release_date") or "")[:10],
            last_updated=(row.get("date_modified") or "")[:10],
            sequencing_platform=row.get("sequencing_platform") or "",
            assembly_level=row.get("genome_status") or "",
            genome_length=row.get("genome_length"),
            completeness=row.get("checkm_completeness"),
            file_url=f"{API}/genome_sequence/?eq(genome_id,{row.get('genome_id', '')})&limit(100000)&http_accept=application/dna+fasta",
            data_use_terms="BV-BRC public data",
            raw_metadata=row,
        )
        set_country(rec, row.get("isolation_country") or row.get("geographic_location"))
        return rec

    # --------------------------------------------------------------- download
    def download(self, record: StandardRecord, dest_dir: Path) -> StandardRecord:
        dest_dir = Path(dest_dir)
        dest_dir.mkdir(parents=True, exist_ok=True)
        final = dest_dir / f"{record.accession}.fna.gz"
        try:
            if not (final.exists() and validate_fasta(final)["valid"]):
                r = self.http.request("GET", record.file_url)
                tmp = final.with_name(final.name + ".part")
                with gzip.open(tmp, "wb") as out:
                    out.write(r.content)
                result = validate_fasta(tmp)
                if not result["valid"]:
                    tmp.rename(tmp.with_name(tmp.name + ".invalid"))
                    raise OSError(f"Invalid FASTA: {result['error']}")
                if record.genome_length and result["total_length"] != record.genome_length:
                    tmp.rename(tmp.with_name(tmp.name + ".invalid"))
                    raise OSError(f"Length mismatch: file {result['total_length']} vs metadata {record.genome_length}")
                tmp.replace(final)
            record.file_path, record.file_size = str(final), final.stat().st_size
            record.checksum, record.download_status = "md5:" + md5_file(final), "DOWNLOADED"
        except (OSError, requests.RequestException) as exc:
            record.download_status = f"FAILED: {type(exc).__name__}: {exc}"[:300]
            log.error("BV-BRC download failed for %s: %s", record.accession, exc)
        return record

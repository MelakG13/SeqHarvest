"""Raw-read adapter (ENA + NCBI SRA). Wraps the existing, proven discovery client and FASTQ download manager so that
reads use the same query model, standardized metadata, duplicate grouping and reports as the genome adapters."""

from __future__ import annotations

import copy
import logging
import uuid
from pathlib import Path
from typing import Any, Iterator

from .base import LOCAL, REMOTE, LookupResult, RepositoryAdapter, SearchQuery
from ..record_filters import filter_run_rows
from .schema import StandardRecord

log = logging.getLogger("UniversalRetrieval")


REPO_LABELS = {"ENA": "ENA", "NCBI": "NCBI_SRA", "NCBI_SRA": "NCBI_SRA", "DDBJ": "DDBJ", "BOTH": "ENA"}


class ReadsAdapter(RepositoryAdapter):
    """Shared base for the raw-read repositories. Concrete adapters: ENA, NCBI SRA, DDBJ (below). Instantiated directly it
    searches every source the legacy discovery engine supports (ENA + NCBI) and is kept for backwards compatibility."""
    name = "reads"
    label = ""                               # repository label written to records (empty: taken from the row)
    sources: tuple[str, ...] = ()            # legacy discovery sources this adapter uses (empty: configuration decides)
    is_reads = True
    group_alias = False                      # set on the bare class below (it is the legacy "reads" group, not a repository)
    supported_data_types = ("raw_reads",)
    terms_url = "https://www.ebi.ac.uk/ena/browser/about/policies"
    capabilities = {
        "organism": REMOTE, "geography": REMOTE, "library_strategy": REMOTE, "platform": LOCAL,
        "collection_date": LOCAL, "submission_date": LOCAL, "last_updated": LOCAL, "host": LOCAL,
        "isolation_source": LOCAL, "genome_length": "unsupported", "assembly_level": "unsupported",
    }

    def __init__(self, options=None, email="", client=None, manager_factory=None):
        super().__init__(options, email)
        self.config: dict[str, Any] = {}
        self.output_dir = Path(self.options.get("output_dir", "results/reads"))
        self._client = client
        self._manager_factory = manager_factory
        self._database = None
        self._chunk_failures: list = []

    def configure(self, config: dict[str, Any], output_dir: Path) -> None:
        self.config = config
        self.output_dir = Path(output_dir)
        self.email = config.get("ncbi", {}).get("email", "")

    # -------------------------------------------------------------- helpers
    def legacy_config(self, q: SearchQuery) -> dict[str, Any]:
        """Translate the universal query into the config dict the ENA/SRA client understands."""
        cfg = copy.deepcopy(self.config) if self.config else {}
        for key in ("ncbi", "organism", "search", "geography", "filters", "date_filter", "download", "output"):
            cfg.setdefault(key, {})
        cfg["organism"] = dict(cfg["organism"], names=list(q.names), taxids=list(q.taxids),
                               all_organisms=q.all_organisms and not (q.names or q.taxids))
        cfg["geography"] = dict(cfg["geography"], continent="", continents=[], regions=[],
                                countries=list(q.countries or []), scope="countries" if q.countries else "global")
        if q.countries and q.missing_geography == "include":
            # records with no country can only be found by not filtering on it remotely or in the legacy engine;
            # the adapter's own local filter (passes_local_filters) then applies the explicit missing=include policy
            cfg["geography"].update(countries=[], scope="global")
            cfg["search"].update(ena_country_prefilter=False, ncbi_country_prefilter=False)
        if self.sources:
            cfg["search"]["sources"] = list(self.sources)
        cfg["search"]["library_strategy"] = q.library_strategies[0] if len(q.library_strategies) == 1 else ""
        cfg["search"]["library_strategies"] = list(q.library_strategies) if len(q.library_strategies) > 1 else []
        if q.platforms:
            cfg["search"]["platforms"] = list(q.platforms)
        if q.max_results:
            cfg["search"]["max_results"] = q.max_results
            cfg["search"]["discovery_mode"] = "bounded"
        f = cfg["filters"]
        for field, start, end in (("collection", q.collection_start, q.collection_end),
                                  ("submission", q.submission_start, q.submission_end),
                                  ("update", q.update_start, q.update_end)):
            if start: f[f"{field}_date_from"] = str(start)
            if end: f[f"{field}_date_to"] = str(end)
        if q.collection_start or q.collection_end:
            cfg["date_filter"] = dict(cfg["date_filter"], field="collection", missing=q.missing_dates)
        pre = str(cfg["search"].get("ena_date_prefilter", "auto")).lower()
        if (q.collection_start or q.collection_end) and q.missing_dates != "include" and (
                pre == "true" or (pre == "auto" and q.max_results)):
            # ENA's collection_date is free text for partial dates, so a server-side cut can lose a few records a local
            # check would keep: acceptable for a bounded sample (without it a window can leave 0 of the inspected
            # candidates), never applied to exhaustive searches unless asked for (search.ena_date_prefilter: true).
            cfg["date_filter"] = dict(cfg["date_filter"], server_side=True)
        cfg["output"]["base_dir"] = str(self.output_dir)
        return cfg

    def _get_client(self):
        if self._client is None:
            from ..discovery import SequenceRepositoryClient
            ncbi = self.config.get("ncbi", {})
            self._client = SequenceRepositoryClient(
                email=ncbi.get("email", self.email), api_key=ncbi.get("api_key", ""),
                retries=int(ncbi.get("max_retries", 5)),
                ena_requests_per_second=float(self.config.get("search", {}).get("ena_requests_per_second", 2)),
            )
            self._client.ncbi_history = str(self.config.get("search", {}).get("ncbi_history", "auto")).lower()
            self._client.ena_lookup_batch_size = int(self.config.get("search", {}).get("ena_lookup_batch_size", 200))
        return self._client

    def _db(self):
        if self._database is None:
            from ..database import RunDatabase
            self._database = RunDatabase(self.output_dir / "database" / "runs.sqlite")
        return self._database

    # --------------------------------------------------------------- search
    def search(self, query: SearchQuery) -> Iterator[StandardRecord]:
        if "raw_reads" not in query.data_types:
            return
        legacy = self.legacy_config(query)
        client = self._get_client()
        taxids = list(query.taxids)
        if query.names:
            taxids += list(client.resolve_taxids(list(query.names)).values())
        taxids = list(dict.fromkeys(int(t) for t in taxids))
        if not taxids and not legacy["organism"]["all_organisms"]:
            raise ValueError("reads needs organism.names/taxids, or organism.all_organisms: true")
        rows = self._discover(client, legacy, taxids, query)
        inspected = len(rows)
        rows = self._filter(rows, legacy)
        if query.max_results and len(rows) < query.max_results and inspected:
            self.notes.append(f"bounded search: {inspected} candidate runs were inspected, {len(rows)} matched the geography/date "
                              "re-check; more may exist beyond the inspected pool - run without --max-results to be exhaustive.")
        wanted = set(query.countries or [])
        for row in rows:
            rec = self.to_record(row)
            if wanted and query.missing_geography == "include" and rec.country and rec.country not in wanted:
                continue                      # legacy geography filter was off so that country-less runs survive
            yield rec
        if getattr(self, "_chunk_failures", None):
            groups = "; ".join(", ".join(c) for c, _ in self._chunk_failures)
            raise RuntimeError(f"{len(self._chunk_failures)} country group(s) could not be retrieved ({groups}); "
                               f"first error: {self._chunk_failures[0][1]}")

    # ---------------------------------------------------------- accession lookup
    def lookup_accessions(self, accessions: list[str], query: SearchQuery) -> LookupResult:
        """Look run accessions up in this repository, ignoring organism/country/date filters (reconciliation)."""
        asked = [a for a in dict.fromkeys(accessions) if a]
        out = LookupResult()
        rows, failed = self._lookup_rows(asked)
        out.failed.update(failed)
        from ..geography import iter_records_by_geography
        located = list(iter_records_by_geography(rows)) if rows else []
        for row in located:
            out.found.append(self.to_record(row))
        have = {r.accession for r in out.found}
        out.not_found = set(asked) - have - set(out.failed)
        return out

    def expand_accessions(self, kind: str, accessions: list[str], query: SearchQuery, max_runs: int) -> LookupResult:
        out = LookupResult()
        if not self.sources:
            raise NotImplementedError(f"{self.name} does not support {kind} expansion")
        result = self._get_client().expand_runs(self.sources[0], kind, accessions, max_runs,
                                                int(self.config.get("expanded_discovery", {}).get("batch_size", 20)))
        from ..geography import iter_records_by_geography
        out.found = [self.to_record(r) for r in iter_records_by_geography(result["rows"])] if result["rows"] else []
        out.failed, out.truncated, out.stats = result["failed"], result["truncated"], result["stats"]
        return out

    def _lookup_rows(self, accessions: list[str]) -> tuple[list[dict[str, Any]], dict[str, str]]:
        source = (self.sources or ("ENA",))[0]
        result = self._get_client().lookup_runs(
            source, accessions, int(self.config.get("reconciliation", {}).get("batch_size", 40)))
        return result["rows"], result["failed"]

    def _discover(self, client, legacy: dict[str, Any], taxids: list[int], query: SearchQuery) -> list[dict[str, Any]]:
        """Candidate run rows from this adapter's repository. Overridden by repositories that do not use the legacy engine."""
        return self._search_in_country_chunks(client, legacy, taxids, query)

    def _search_in_country_chunks(self, client, legacy: dict[str, Any], taxids: list[int], query: SearchQuery) -> list[dict[str, Any]]:
        """Exhaustive multi-country searches (a continent is 50+ countries) are sent as several smaller requests instead of
        one huge one: a single long-running request is fragile on slow networks and proxies, and a failed chunk can be
        retried without losing the others. Results are merged by run accession. A chunk that still fails after the client's
        own retries is reported at the end (the records of the other chunks are kept and the repository is marked partial)."""
        from ..discovery import ena_country_prefilter_enabled
        countries = list(legacy["geography"].get("countries") or [])
        size = int(legacy["search"].get("country_chunk_size", 6) or 0)
        # Without the server-side country pre-filter every request would be the same global query: splitting only helps when on.
        if query.max_results or size < 1 or len(countries) <= size or not ena_country_prefilter_enabled(legacy):
            return client.search(legacy, taxids, database=self._db(), search_id=uuid.uuid4().hex[:12])
        chunks = [countries[i:i + size] for i in range(0, len(countries), size)]
        merged: dict[str, dict[str, Any]] = {}
        failed: list[tuple[list[str], str]] = []
        for n, chunk in enumerate(chunks, 1):
            sub = copy.deepcopy(legacy)
            sub["geography"]["countries"] = chunk
            try:
                part = client.search(sub, taxids, database=self._db(), search_id=uuid.uuid4().hex[:12])
            except Exception as exc:                     # noqa: BLE001 - recorded and re-raised below, never skipped silently
                log.error("reads: country group %d/%d (%s) failed: %s: %s", n, len(chunks), ", ".join(chunk), type(exc).__name__, exc)
                failed.append((chunk, f"{type(exc).__name__}: {exc}"))
                continue
            for row in part:
                merged.setdefault(row.get("run_accession") or f"_{len(merged)}", row)
            log.info("reads: country group %d/%d (%s): %d runs (%d unique so far)", n, len(chunks), ", ".join(chunk), len(part), len(merged))
        self._chunk_failures = failed
        self.notes.append(f"search split into {len(chunks)} country groups of up to {size} countries")
        if failed:
            self.notes.append("INCOMPLETE - failed country groups: " + "; ".join(", ".join(c) for c, _ in failed))
        return list(merged.values())

    def _filter(self, rows: list[dict[str, Any]], legacy: dict[str, Any]) -> list[dict[str, Any]]:
        return filter_run_rows(rows, legacy)

    @staticmethod
    def to_record(row: dict[str, Any]) -> StandardRecord:
        layout = str(row.get("library_layout", "")).upper()
        sizes = [int(x) for x in str(row.get("fastq_bytes") or row.get("size_bytes") or "").replace(",", ";").split(";") if x.strip().isdigit()]
        country = row.get("sample_origin_country") or ""
        return StandardRecord(
            repository=REPO_LABELS.get(str(row.get("source_database") or "ENA").upper(), str(row.get("source_database"))),
            accession=row.get("run_accession", ""),
            data_type="raw_reads",
            sample_id=row.get("sample_alias", "") or row.get("secondary_sample_accession", ""),
            biosample_accession=row.get("biosample_accession", ""),
            bioproject_accession=row.get("bioproject_accession", ""),
            sra_accession=row.get("run_accession", ""),
            experiment_accession=row.get("experiment_accession", ""),
            study_accession=row.get("study_accession", ""),
            sra_sample_accession=row.get("secondary_sample_accession", "") or row.get("sample_accession", ""),
            pathogen=row.get("organism", "") or row.get("scientific_name", ""),
            taxid=str(row.get("taxid", "")),
            strain=row.get("strain", ""),
            host=row.get("host_scientific_name", "") or row.get("host", ""),
            isolation_source=row.get("isolation_source", ""),
            country=country, country_raw=row.get("collection_location_raw", ""),
            continent=row.get("continent", ""),
            collection_date=str(row.get("collection_date", "")),
            submission_date=str(row.get("first_created", "") or row.get("submission_date", "")),
            release_date=str(row.get("release_date", "")),
            last_updated=str(row.get("last_update_date", "")),
            sequencing_platform=row.get("sequencing_platform", "") or row.get("instrument_platform", ""),
            instrument_model=row.get("instrument_model", ""),
            library_strategy=str(row.get("library_strategy", "")).upper(),
            library_source=row.get("library_source", ""), library_selection=row.get("library_selection", ""),
            read_type="PAIRED" if "PAIR" in layout else ("SINGLE" if layout else ""),
            file_url=row.get("fastq_ftp", ""),
            file_size=sum(sizes) or None,
            expected_checksum=str(row.get("fastq_md5", "") or ""),
            data_use_terms="INSDC public data",
            raw_metadata=row,
        )

    # ------------------------------------------------------------- download
    def _manager(self, dest: Path):
        if self._manager_factory:
            return self._manager_factory(dest, self._db())
        from ..fastq_download import FastqDownloadManager
        from ..http_retry import RetryPolicy
        from ..sra_conversion import SraFastqConverter
        d = self.config.get("download", {})
        converter = SraFastqConverter(
            output_dir=dest, threads=int(d.get("conversion_threads", d.get("threads", 4))), temp_dir=d.get("temp_dir"),
            sra_cache_dir=d.get("sra_cache_dir"), prefetch_command=str(d.get("prefetch_command", "prefetch")),
            fasterq_command=str(d.get("fasterq_command", "fasterq-dump")), pigz_command=str(d.get("pigz_command", "pigz")),
            gzip_command=str(d.get("gzip_command", "gzip")), retries=int(d.get("max_retries", 2)),
            directory_template=self.config.get("output", {}).get("directory_structure"),
            memory_mb=d.get("memory_per_process_mb"),
        ) if d.get("ncbi_fallback", True) else None
        return FastqDownloadManager(
            output_dir=dest, database=self._db(), threads=int(d.get("threads", 4)), retries=int(d.get("max_retries", 5)),
            connect_timeout=float(d.get("connect_timeout_seconds", 30)), read_timeout=float(d.get("read_timeout_seconds", 600)),
            backoff_initial=float(d.get("backoff_initial_seconds", 1)), backoff_max=float(d.get("backoff_max_seconds", 30)),
            directory_template=self.config.get("output", {}).get("directory_structure"),
            force_redownload=bool(d.get("force_redownload", False)), skip_existing=bool(d.get("skip_existing", True)),
            sra_converter=converter,
            retry_policy=RetryPolicy.from_config(d, backoff_initial=float(d.get("backoff_initial_seconds", 1)),
                                                 backoff_max=float(d.get("backoff_max_seconds", 30))),
        )

    def download_many(self, records: list[StandardRecord], dest_dir: Path) -> list[StandardRecord]:
        manager = self._manager(Path(dest_dir))
        results = manager.download_all([r.raw_metadata for r in records])
        for rec, res in zip(records, results):
            if res.get("status") == "downloaded":
                rec.download_status = "DOWNLOADED"
                rec.file_path = ";".join(res.get("paths", []))
                rec.checksum = ";".join("md5:" + c for c in res.get("checksums", []))
                try:
                    rec.file_size = sum(Path(p).stat().st_size for p in res.get("paths", []))
                except OSError:
                    pass
            else:
                rec.download_status = f"FAILED: {res.get('error', 'unknown error')}"[:300]
            self._attach_transfer_info(rec, res)
        return records

    @staticmethod
    def _attach_transfer_info(rec: StandardRecord, res: dict) -> None:
        """Keep HTTP status/retry counts and quarantined-file notes on the record (raw_metadata, not the schema)."""
        info = {}
        if res.get("http"):
            info["http"] = res["http"]
        if res.get("invalid_files"):
            info["invalid_files"] = res["invalid_files"]
            info["recovered_from_invalid"] = bool(res.get("recovered_from_invalid"))
        if info and isinstance(rec.raw_metadata, dict):
            rec.raw_metadata["_transfer"] = info

    def download(self, record: StandardRecord, dest_dir: Path) -> StandardRecord:
        return self.download_many([record], dest_dir)[0]


class EnaReadsAdapter(ReadsAdapter):
    """European Nucleotide Archive: portal API, direct FASTQ URLs and md5s."""
    name = "ena"
    group_alias = False
    label = "ENA"
    sources = ("ENA",)


class NcbiSraReadsAdapter(ReadsAdapter):
    """NCBI SRA: Entrez/RunInfo metadata (independent of ENA's index). Files come from NCBI's own FASTQ links when it
    publishes them, otherwise through the SRA Toolkit (prefetch + fasterq-dump)."""
    name = "ncbi_sra"
    group_alias = False
    label = "NCBI_SRA"
    sources = ("NCBI",)
    terms_url = "https://www.ncbi.nlm.nih.gov/home/about/policies/"


class DdbjReadsAdapter(ReadsAdapter):
    """DDBJ Search / DRA (search goes through BioSample; see modules/ddbj_client.py). Records have no FASTQ URL, so
    downloads use the SRA Toolkit route. A failure or an unrecognised response marks this repository failed - it is never
    reported as an empty success and never replaced silently by another repository."""
    name = "ddbj"
    group_alias = False
    label = "DDBJ"
    sources = ()
    terms_url = "https://www.ddbj.nig.ac.jp/policies-e.html"
    capabilities = {**ReadsAdapter.capabilities, "geography": LOCAL, "collection_date": LOCAL, "host": LOCAL,
                    "isolation_source": LOCAL, "library_strategy": LOCAL}

    def __init__(self, options=None, email="", client=None, manager_factory=None, ddbj_client=None):
        super().__init__(options, email, client=client, manager_factory=manager_factory)
        self._ddbj = ddbj_client

    def _get_ddbj(self):
        if self._ddbj is None:
            from ..ddbj_client import DdbjClient
            self._ddbj = DdbjClient(self.options)
        return self._ddbj

    def _resolve_taxids(self, query: SearchQuery) -> list[int]:
        taxids = list(query.taxids)
        if query.names:
            try:
                taxids += list(self._get_client().resolve_taxids(list(query.names)).values())
            except Exception as exc:  # noqa: BLE001 - names are then sent to DDBJ as text, and this is reported
                self.notes.append(f"taxonomy resolution failed ({type(exc).__name__}); organism names were sent to DDBJ as text")
        return list(dict.fromkeys(int(t) for t in taxids))

    def search(self, query: SearchQuery) -> Iterator[StandardRecord]:
        if "raw_reads" not in query.data_types:
            return
        legacy = self.legacy_config(query)
        taxids = self._resolve_taxids(query)
        if not taxids and not query.names and not legacy["organism"]["all_organisms"]:
            raise ValueError("ddbj needs organism.names/taxids")
        if not taxids and not query.names:
            raise ValueError("ddbj cannot enumerate every organism (service limit of 10,000 records per query); give an organism")
        client = self._get_ddbj()
        rows: list[dict[str, Any]] = []
        targets: list[tuple[int | None, str]] = [(t, "") for t in taxids] or [(None, n) for n in query.names]
        for taxid, name in targets:
            rows.extend(client.search_runs(taxid=taxid, name=name, countries=query.countries,
                                           max_results=(query.max_results * 5 if query.max_results else None)))
        rows = list({r["run_accession"]: r for r in rows}.values())
        inspected = len(rows)
        self._attach_biosample_metadata(rows, query)
        rows = self._filter(rows, legacy)
        self.notes.extend(getattr(client, "notes", []) or [])
        if client.incomplete_reason:
            self.notes.append("INCOMPLETE: " + client.incomplete_reason)
        wanted = set(query.countries or [])
        for row in rows:
            rec = self.to_record(row)
            if wanted and query.missing_geography == "include" and rec.country and rec.country not in wanted:
                continue
            yield rec
        if client.incomplete_reason:
            raise RuntimeError("DDBJ result incomplete: " + client.incomplete_reason)
        if query.max_results and len(rows) < query.max_results and inspected:
            self.notes.append(f"bounded search: {inspected} candidate runs inspected, {len(rows)} matched")

    def _lookup_rows(self, accessions):
        client = self._get_ddbj()
        rows: list[dict[str, Any]] = []
        failed: dict[str, str] = {}
        for accession in accessions:
            try:
                row = client.run(accession)
            except Exception as exc:  # noqa: BLE001 - blocked/unreachable service: could not check, not 'absent'
                failed[accession] = f"{type(exc).__name__}: {exc}"[:300]
                if len(failed) >= 3 and not rows:          # evidently unavailable: stop asking, mark the rest unchecked
                    reason = failed[accession]
                    for other in accessions:
                        failed.setdefault(other, reason)
                    break
                continue
            if row is not None:
                rows.append(row)
        if rows:
            self._attach_biosample_metadata(rows, SearchQuery(countries=[]))
            self._attach_experiment_metadata(rows)
        return rows, failed

    def _attach_experiment_metadata(self, rows: list[dict[str, Any]]) -> None:
        """A DDBJ run entry has no library strategy/platform; they live in the linked experiment. Failures are counted and stated."""
        client, cache, failed = self._get_ddbj(), {}, 0
        for row in rows:
            ex = row.get("experiment_accession", "")
            if not ex or row.get("library_strategy"):
                continue
            if ex not in cache:
                try:
                    cache[ex] = client.experiment(ex)
                except Exception as exc:  # noqa: BLE001
                    failed += 1
                    cache[ex] = {}
                    log.debug("ddbj experiment %s: %s", ex, exc)
            for k, v in cache[ex].items():
                if v and not row.get(k):
                    row[k] = v
        if failed:
            self.notes.append(f"INCOMPLETE METADATA: {failed} DDBJ experiment lookups failed; library strategy/platform stay blank for those runs")

    def _attach_biosample_metadata(self, rows: list[dict[str, Any]], query: SearchQuery) -> None:
        """DDBJ run entries carry no geography; fetch it from the BioSample record when a geography/date/host filter needs it.
        Lookups are capped (adapters.ddbj.max_biosample_lookups, default 20000); runs beyond the cap keep blank values and
        are then handled by the missing-metadata policy - and the shortfall is stated in the notes."""
        need = query.countries is not None or query.collection_start or query.collection_end or query.hosts or query.isolation_sources
        if not need:
            return
        cap = int(self.options.get("max_biosample_lookups", 20000))
        cache: dict[str, dict[str, str]] = {}
        failed = skipped = 0
        client = self._get_ddbj()
        for row in rows:
            bs = row.get("biosample_accession", "")
            if not bs or row.get("geo_loc_name") or row.get("country") or (row.get("ddbj_entry") or {}).get("biosample"):
                continue                       # already filled from the BioSample search, or nothing to look up
            if bs not in cache:
                if len(cache) >= cap:
                    skipped += 1
                    continue
                try:
                    cache[bs] = client.biosample(bs)
                except Exception as exc:  # noqa: BLE001 - counted and reported below
                    failed += 1
                    cache[bs] = {}
                    log.debug("ddbj biosample %s: %s", bs, exc)
            for k, v in cache[bs].items():
                if v and not row.get(k):
                    row[k] = v
        if failed or skipped:
            self.notes.append(f"INCOMPLETE METADATA: {failed} BioSample lookups failed and {skipped} runs were beyond the lookup cap; "
                              "their geography/date/host fields stay blank and the missing-metadata policy applies to them")

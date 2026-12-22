# Developer guide

```
pipeline.py                     CLI entry; legacy read-discovery commands + `genomes` dispatch
modules/adapters/
  schema.py     StandardRecord (single metadata schema)      dates.py    partial-date intervals
  base.py       SearchQuery, RepositoryAdapter, filter plan  http.py     retries, backoff, resumable verified download
  ncbi_datasets.py ncbi_virus.py pathoplexus.py bvbrc.py reads.py       repository adapters
  dedup.py      cross-repository duplicate groups            fingerprint.py  sequence hashes
  validate.py   FASTA validation                             workflow.py `genomes` CLI orchestration
  store.py      SQLite record store (streaming, scope, state) store-based SQL dedup (same rules as dedup.py)
modules/ record_filters.py entrez_paging.py discovery.py fastq_download.py sra_conversion.py database.py geography.py ...   read discovery/download engine
nextflow/ containers/ profiles/ tests/ validation/
```

**Filter model.** Each adapter declares per filter `remote` (server enforces), `local` (re-checked after retrieval) or
`unsupported`. `workflow --dry-run` prints this plan. Remote results are trusted only for filters in `TRUST_REMOTE`;
dates, normalized country and missing-date policy are always applied locally.

**Tests.** `pytest` runs offline mocks (HTTP, pagination, retry/resume, checksums, dedup, geography, dates, taxonomy,
config, raw reads). `RUN_LIVE=1 pytest` adds live API checks. `validation/run_demonstrations.sh` runs the real-world demonstrations.

**Record store.** `genomes` never holds the result set in memory: adapters stream into `RecordStore.add_many`, grouping, summary and outputs
run against the database. `begin_search()` takes earlier rows out of scope (`in_scope=0`) without deleting their download state, so repeating a
search resumes. `python validation/scale_check.py 1000000` reproduces the scale numbers.

**Legacy modules.** `searcher / validator / metadata_curator / reporter / african_countries / downloader` have no importers (see [AUDIT.md](AUDIT.md)) and are
scheduled for `_to_delete/`. Do not add new imports of them.

**Tests that matter when you change geography, dates or dedup.** `tests/test_scope_validation.py`, `tests/test_adapters.py`, `tests/test_store_scale.py`.

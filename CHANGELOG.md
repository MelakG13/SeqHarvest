# Changelog

## Unreleased - 2026-12-24 (download run killed by "database is locked")
### Fixed
- **A full download run aborted with `sqlite3.OperationalError: database is locked`** (live, Africa *A. baumannii*, 16 download threads, about 8.5 h in; 11 earlier runs had already been marked `FAILED: database is locked`). Cause: the per-run status database (`runs.sqlite`) used SQLite's default journal mode with a full flush on every commit, so under heavy disk load a writer could wait longer than the 30 s busy timeout. It now uses WAL with `synchronous=NORMAL` and a 120 s timeout (the record store already did). This is the likely cause, judged from the code; the lock itself was not reproduced on the workstation.
- **Recording a failed run could end the whole run.** The handler that marks a run `FAILED` wrote to the same database and, if that also failed, raised out of the download loop. A database error there is now logged, the run is still reported as failed, and it is retried the next time the same command is started.
### Tests
- Two new tests (WAL plus 16 concurrent writers; failure bookkeeping errors do not abort the batch). Both fail on the previous code. 409 tests.

## Unreleased - 2026-12-23 (summary hygiene)
### Fixed
- **"RECONCILIATION INCOMPLETE" shown when there was nothing to reconcile.** If every run was already found in two or more repositories by the query (live: ENA + DDBJ, 3 runs), reconciliation was reported incomplete. It is now reported complete with the statement "Nothing to reconcile".
- **API key written to `retrieval_summary.json`.** The summary's `query.extra` copied the adapter options, including the NCBI API key. Credential-looking values (`api_key`, `token`, `secret`, `password`, ...) are now replaced by `***` in the summary; the live options are unchanged. Summaries written before this fix, from a run that had `NCBI_API_KEY` set, contain the key: regenerate the key at NCBI and delete or redact those files.
- **New `--exclude-accession`** (repeatable or comma-separated): leaves the listed run/assembly accessions out of the scope in every repository, before reconciliation and download. Nothing is deleted; the summary lists them under `user_exclusions` (and says when an accession was not in the search). Use it for records you decide against, for example a run whose taxonomy differs between ENA and NCBI.
- `by_collection_year` counted free text such as "missing" under the year `miss`; only values that start with a four-digit year are counted, everything else is `Unknown`.

## Unreleased - 2026-12-22 (DDBJ search fixed against the live API)
### Fixed
- **DDBJ search returned HTTP 422** (`taxonomyId` is not a parameter of `/entries/sra-run/`). Live probes on the workstation showed the run endpoint cannot be searched by taxon at all (`organism`, `geoLocName`, `libraryStrategy` return 0 for every value, e.g. human and *E. coli* too) and that run entries carry no organism, platform, country or date. DDBJ discovery now goes **BioSample** (numeric `organism` taxid, optional `geoLocName` per country, `cursor` paging) -> linked **sra-experiment** (library strategy/source/selection/layout, platform, instrument) -> runs. A bare organism *name* is refused (DdbjError) instead of falling back to a text search that misses runs.
- **DDBJ records found by reconciliation had blank organism/country/date/platform/strategy**: lookups now read organism, geography, date, host and strain from the linked BioSample (top-level fields and `properties.BioSample.Attributes`) and library/platform from the linked experiment.
- Incomplete DDBJ results are flagged (BioSample cap, truncated cross-reference lists, experiments that could not be fetched); failures still raise and are reported `failed`.
### Tests
- Fixtures from real DDBJ responses in `tests/fixtures/ddbj/`; 402 tests. Live check on the workstation: Egypt/WGS, 10 DDBJ records, complete metadata, all cross-located in ENA and NCBI_SRA.

## Unreleased - 2026-12-19 (second review: taxonomy, caps, reconciliation efficiency, checksum default)
### Changed
- **`download.verify_on_resume` now defaults to `checksum`** (was `size`); `--verify-on-resume none|exists|size|checksum` per run. `size`, `exists` and `none` are reported as not verifying contents; files without a recorded md5 are `content_not_verifiable`, never "verified". The summary has `resume_verification`.
- **Expanded discovery uses NCBI Taxonomy**: a descendant of the queried taxon is no longer a conflict. New `match_status` values `taxonomy_relationship_unverified` (hierarchy unavailable) and `unconfirmed_broader_taxon`; `conflicting_metadata` for organism only when both lineages are known and unrelated. The name-prefix heuristic was removed. New `modules/adapters/taxonomy.py`; `taxonomy.enabled`.
- **Caps are transparent**: per project/sample reported total, retrieved, retained, excluded by cap, pagination complete, and the responsible accession; `exhaustive: false` and `NOT EXHAUSTIVE` whenever a cap, failure or error occurred (also in `completeness`).
- **Reconciliation is cached and resumable**: answers kept across runs (`found` always, `not_found` for `reconciliation.cache_days`, `could_not_check` never), chunked and saved per chunk (`chunk_size`), `max_failed_chunks`, `RECONCILIATION INCOMPLETE` in the report. The `reconciliation` table gained `current`; `reconciliation.tsv` lists the current run's answers.
### Renamed (2026-12-22)
- Project name **SeqHarvest** (package `seqharvest`, command `seqharvest`; `universal-wgs` kept as an alias), repository `MelakG13/SeqHarvest`, `CITATION.cff` author and URL, copyright holder.
### Release preparation (2026-12-20)
- `scripts/release_check.py` (read-only pre-commit audit), `scripts/prepare_release.sh` (dry-run plan), `docs/RELEASE.md`.
- ENA 403 on bounded continent searches investigated: proxy limit on URL length, not a software defect (docs/VALIDATION.md 5e).
- Verified: clean-venv install, 396 tests on Python 3.11 and 3.13.
### Tests
- 396 offline tests pass (also with the network disabled). New/changed: taxonomy hierarchy, truncation statistics, reconciliation cache/chunks/failure, checksum default.
### Not verified live
- HTTP 429/403, DDBJ, expanded discovery at scale, Nextflow/Docker/Apptainer. See docs/VALIDATION.md section 5d for what was run for real.

## Unreleased - 2026-12-19 (robustness: repair, retries, reconciliation)
### Added
- **Corrupted/truncated download repair** (`modules/fastq_download.py`): an existing or previously downloaded file that fails size, md5 or FASTQ/gzip validation is preserved as `.invalid` (+ `.json` note with the failure), re-downloaded and validated before it counts as downloaded; fresh transfers failing validation are kept as `.part-invalid` and retried (`download.max_verification_retries`). `download.verify_on_resume: none|exists|size|checksum`.
- **HTTP retry policy** (`modules/http_retry.py`): 429 with exponential backoff and `Retry-After`; 403 retried only on evidence of a transient restriction, otherwise a clear access error after `retry_403_unverified` confirmation retries; other 4xx fail at once. All limits configurable; HTTP status, retry count and outcome are recorded per run.
- **Accession reconciliation** (`modules/adapters/reconcile.py`): runs found in one repository are looked up by accession in the others (`found` / `not_found` / `could_not_check`), kept apart from the search results (`reports/reconciliation.tsv`, `discovery_method`), and reported in five distinct groups. Unreachable repositories are never described as "no matching records". `--reconcile on|off`.
- **Optional expanded discovery** (`--expand-discovery`, `modules/adapters/expand.py`): other runs of found BioProjects/BioSamples, with explicit provenance and local `match_status`; missing/conflicting organism or geography is never auto-confirmed and such records are not downloaded by default.
- Schema fields `discovery_method`, `discovery_detail`, `match_status`, `match_detail`; `DdbjClient.run()`; `SequenceRepositoryClient.lookup_runs()/expand_runs()`.
- Tests: `tests/test_robust_download.py` (25), `tests/test_reconciliation.py` (20).
### Fixed
- A flipped byte inside a gzip stream raised `zlib.error` (not caught as a validation failure) and crashed the run's validation; it is now an ordinary validation error.
- An existing file with a wrong checksum/size made the run fail permanently ("Existing file checksum mismatch") instead of being re-downloaded.
- A transient HTTP 403 failed a run without any retry.
- A restart trusted every file marked DOWNLOADED as long as it existed; it now checks recorded size (default) or md5.
### Not verified
- 429/403 behaviour against a real server (could not be provoked); DDBJ lookup; expanded discovery against live repositories; Nextflow/Docker/Apptainer.

## Unreleased - 2026-12-19 (multi-repository raw reads)
### Added
- Raw reads are searched in three independent repositories: `ena`, `ncbi_sra` and `ddbj` (`modules/adapters/reads.py`, `modules/ddbj_client.py`). `--repository all|auto` (default) searches every applicable one; names, comma lists, aliases and the group `reads` are accepted; `--read-source` restricts the raw-read repositories. A failing repository is reported, never replaced silently by another.
- Record labels `ENA`, `NCBI_SRA`, `DDBJ`; new schema fields `experiment_accession`, `study_accession`, `sra_sample_accession`, `expected_checksum` (old databases are migrated automatically).
- Cross-repository dedup for raw reads: same run accession or identical md5 set (`read_checksum`); runs of one BioSample are never grouped. The preferred copy is the one with a direct FASTQ URL; a failed preferred copy is retried through the other repository's copy.
- Report: per-repository status, records, unique runs/samples, only-here/shared counts, missing metadata, direct-FASTQ vs SRA-route counts, download status, drops by filter reason; cross-repository overlap; a `completeness` statement that never claims global completeness (`modules/adapters/report.py`, `validation/compare_repositories.py`).
### Fixed
- A repository that failed part-way lost the records of its last unflushed batch (up to 2,000) from the store; they are now kept and the repository is `failed_partial`.
- The summary listed `missing_dates: exclude` as if it were a filter although no date range was set (and the report then showed unknown dates). The policy is now shown only with a date range, each filter is described in `filters`, and unknown/unusable dates (`unknown`, `not collected`...) are counted as missing in every report.
- A shared post-search filter check (`local_filter_failure`) now applies geography, date, platform and library-strategy filters identically to every repository and reports what it removed; platform names match with `_`/space ignored.
### Not verified
- DDBJ Search API: written from its public documentation, tested with fixtures only (host not reachable from the development sandbox).

## 0.3.0 - 2026-12-19 (final development / QA phase)
### Fixes found by the Africa A. baumannii raw-reads run
- ENA country pre-filter: wildcard names containing a space match nothing on ENA (`South Africa*` -> 0, `South Africa` -> 80), so multi-word countries were silently lost. Every name is now matched exactly, single words also with a wildcard (`ena_country_clause`). Found by comparing the pipeline's per-group counts with ENA's own counts (799 vs 883 runs before, 882 after the local re-check).
- Multi-country exhaustive searches with the country pre-filter on are split into country groups (`search.country_chunk_size`, default 6); failed groups are reported (`failed_partial`), never skipped. New flags `--ena-country-prefilter true|false|auto`, `--country-chunk-size`.
### Resource-aware execution and repository layout
- `modules/resources.py`: detects CPUs, RAM, disk, environment (native/Docker/Apptainer/SLURM) and tools; allocates concurrency with safety margins; `--max-cpus --max-memory --max-processes --download-threads --threads-per-process` (+ `PIPELINE_*`, `resources:`); disk preflight; usage report in `retrieval_summary.json`; `pipeline.py resources` (text, json, nextflow, docker). See docs/RESOURCES.md.
- `fasterq-dump` now receives `--mem`; SRA conversions are bounded by a process semaphore.
- `.gitignore` rewritten (archive, runtime data, sequences, databases, credentials, work dirs); `scripts/organize_repo.sh` moves local clutter to `_local_archive/` (never deletes).
- Runtime output is kept out of the repository: `modules/output_paths.py` (default `<checkout>/../pipeline_output`, `PIPELINE_OUTPUT_DIR`, `--output-dir`; in-repo output refused); profiles, Nextflow, Dockerfile and Apptainer updated; `organize_repo.sh --relocate-data` moves old data folders out.
- Docs consolidated: `INSTALLATION.md` merged into `docs/INSTALL.md`; second audit is `docs/AUDIT.md`.
### Added
- `modules/adapters/store.py`: SQLite record store behind `genomes`; streamed outputs, persisted download state, restart recovery, disk-space preflight (`download.min_free_gb`). 1,000,000-record synthetic test.
- Explicit retrieval modes: exhaustive / bounded, stated in the filter plan, the log and `retrieval_summary.json`.
- Per-repository status (`succeeded`, `succeeded_with_fallback`, `no_records`, `failed`, `failed_partial`, `not_applicable`); `--strict`.
- NCBI SRA discovery without Entrez history (`--ncbi-history auto|true|false`): `[PDAT]` window paging, UID lists, BioSample `geo_loc_name` pre-filter.
- NCBI Virus: fallback when the server answers HTTP 500 to geography / host / completeness filters (diagnosed as a server-side time budget).
- `geography.missing: include|exclude` (explicit policy for records without a country).
- `unique_accessions`, `unique_samples` in the summary; `validation/check_demo.py` (out-of-geography / out-of-window check), `validation/scale_check.py`.
- Example profiles for other pathogens and scopes; `tests/conftest.py`; 261 tests pass offline (the 154 existing ones plus 107 added in both phases).
### Fixed
- ENA collection-date pre-filter sent partial dates (`2022-01`) and got HTTP 500; bounded searches now use it (auto) so a date window cannot leave zero of the inspected candidates.
- ENA `country` terms now include INSDC spellings for every country (Viet Nam, Russian Federation, USA, ...), not only African ones.
- NCBI SRA enrichment by run accession returned HTTP 400; it now resolves the accession to its UID first.
- Duplicate-group ids were 10 hex characters and collided at ~500k groups; now 16.
- Deduplication memory: evidence compacted; decisions streamed to disk.
### Changed
- `_filter_records` and helpers moved from `pipeline.py` to `modules/record_filters.py`.
- Dependencies reduced to what is imported (aiohttp, pysradb, fastparquet, tqdm, pyarrow, biopython, numpy removed).
- `--dry-run` searches into an in-memory store and writes nothing.
### Not changed (needs your action)
- The six unused legacy modules are still in place on your disk; `cleanup_review.sh --legacy-modules` moves them to `_to_delete/` after you confirm.

## 0.2.0 - 2026-12-18
### Added
- `python pipeline.py genomes`: universal retrieval of genomes, assemblies and raw reads through independent adapters
  (NCBI Datasets, NCBI Virus, Pathoplexus, BV-BRC, ENA/SRA reads) sharing one `StandardRecord` schema, one config and one filter engine.
- Geography: `--global`, `--continent`, `--region` (UN sub-regions), `--country`; ENA country pre-filter at the server.
- Partial-date intervals and an explicit missing-date policy; filter plan showing remote / local / unsupported per repository.
- Duplicate grouping across repositories (accession, assembly pair, run accession, file checksum, exact/normalized sequence hash), preferred copy via `repository_priority`; records are never deleted.
- Verified, resumable HTTP downloads with retry/backoff; FASTA validation; restricted Pathoplexus data never downloaded.
- `--library-strategy`, `--platform`, `--accession`, `--read-source`, `--ena-lookup-batch-size`, `bounded_overfetch`.
- Nextflow wrapper, Dockerfile, Apptainer definition (not executed in the development environment), tests (61), CI, docs.
### Changed
- Default `library_strategy` is any (was WGS-only); default geography is global.
- Bounded read discovery with geography now stops after `bounded_overfetch × max_results` ENA candidates.
- API keys are redacted from logs and reports.
### Removed from the default path
- Nothing deleted automatically; unused Africa/*A. baumannii*-specific legacy modules are listed in `cleanup_review.sh --legacy-modules`.

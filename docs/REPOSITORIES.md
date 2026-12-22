# Repository integrations

Verified against the live APIs on 2026-12-18 and 2026-12-19. "Remote" filters are sent to the repository, "local" filters are applied
after retrieval; `python pipeline.py genomes ... --dry-run` prints the exact plan per repository. Every active filter that
has a local equivalent (country, dates, length, host...) is re-checked locally, so results are consistent across repositories.

| Adapter | Data | Auth | Remote filters | Local filters | Download | Notes |
|---|---|---|---|---|---|---|
| `ncbi_datasets` | GenBank/RefSeq assemblies (all taxa) | none (API key raises rate limit) | taxon, assembly level, RefSeq-only, reference-only, release date | country, collection date, host, isolation source, length, platform | `/genome/accession/{acc}/download` (zip, FASTA) | Virus assemblies often lack sample geography here; use `ncbi_virus` for viruses. |
| `ncbi_virus` | NCBI Virus sequences | none | taxon (viral taxa only), geography (continent or country), RefSeq-only | dates, host, length | `/virus/accession/{acc}/genome/download?include_sequence=GENOME` | Non-viral taxa are skipped with a log message. |
| `pathoplexus` | open-data viral genomes (LAPIS) | none for open data | organism, country, collection-date range, release date, length, completeness, latest version, data-use terms | host, platform | LAPIS `unalignedNucleotideSequences` | Organism list is data: `modules/adapters/data/pathoplexus_organisms.yaml` (no list endpoint exists). Restricted data is never downloaded. |
| `bvbrc` | public genomes (bacteria, viruses, ...) | none for public data | taxon lineage, country, collection year, length, completeness | exact dates, host, isolation source | `/genome_sequence/?...&http_accept=application/dna+fasta` | Taxon names are resolved through BV-BRC's own taxonomy. |
| `ena` | raw reads (ENA) | none | taxon, library strategy, platform, optional country pre-filter | normalized country, dates, platform, library strategy | ENA FASTQ (md5 + size checked) | Direct FASTQ links; see "Raw-read repositories" below. |
| `ncbi_sra` | raw reads (NCBI SRA) | none (NCBI e-mail recommended) | taxon, `[PDAT]` windows, optional BioSample `geo_loc_name` pre-filter | normalized country, dates, platform, library strategy | SRA Toolkit (`prefetch` + `fasterq-dump`) | Independent index (Entrez), no FASTQ URLs. |
| `ddbj` | raw reads (DDBJ Search / DRA) | none | taxon | country/dates/host (from the BioSample record), platform, library strategy | SRA Toolkit route | **Not verified against the live service** (host not reachable from the development sandbox); see below. |
| `reads` | group | | | | | Alias for `ena` + `ncbi_sra` + `ddbj`. |

## Access restrictions and data-use terms
The pipeline only retrieves what each repository serves to anonymous users and never tries to get around a gate.

| Repository | What is restricted | What the pipeline does |
|---|---|---|
| Pathoplexus | Some sequences are *restricted-use* until their embargo ends; open data needs no login | Restricted records are never downloaded (`filters.include_restricted` only lists them); `data_use_terms` is stored per record. |
| NCBI Datasets / Virus / SRA | Public data are open; an API key only raises the rate limit (3 to 10 requests/s). Controlled-access (dbGaP) data are not reachable anonymously | No credentials are read from YAML; the key comes from `NCBI_API_KEY` and is redacted from logs and reports. dbGaP is out of scope. |
| ENA | Public data are open; embargoed/private runs are not listed | Nothing to bypass. |
| BV-BRC | Public genomes need no login; private genomes need a personal account | Public only. |
| GISAID | Personal credentials, Database Access Agreement | **Not implemented** (below). |

## Raw-read repositories: selection, integration and reporting
ENA, NCBI SRA and DDBJ are INSDC partners that exchange records, but they run **separate indexes, APIs and download routes**, so the
pipeline treats them as three independent adapters instead of assuming they hold identical records.

| `--repository` value | Searches |
|---|---|
| `all` (default) / `auto` | every applicable repository (`auto` lists only those that serve the requested data types; `all` also reports the others as `not_applicable`) |
| `ena`, `ncbi_sra`, `ddbj` | that repository only |
| `ena,ddbj` or `--repository ena --repository ddbj` | any combination |
| `reads` | `ena` + `ncbi_sra` + `ddbj` |
| `--read-source ENA/NCBI/DDBJ` | restricts the raw-read repositories of whatever was selected |

A repository that fails is **reported as failed** (`failed`, `failed_partial` or `incomplete`) in the status table and in
`retrieval_summary.json`; it is never replaced silently by another one, and the other repositories' records are kept.

**Integration.** Records share one schema and keep their repository label (`ENA`, `NCBI_SRA`, `DDBJ`), original accessions, run/experiment/study/
sample/BioSample/BioProject accessions and the repository's own metadata (`original_metadata.jsonl`). Duplicates are grouped, never removed:
the same run accession in several repositories, or identical sets of file md5 sums, form one group (`deduplication_decisions.tsv`).
Several runs of one BioSample are *separate runs*, not duplicates. The preferred representative is the copy with a direct FASTQ URL (normally ENA),
then the configured `repository_priority`. If the preferred copy fails to download, the run is retried through the other repository's copy
(SRA Toolkit), and the failure stays visible in the abandoned copy's status text.

**Report** (`reports/retrieval_summary.json`, printed at the end of every run): per repository status, records discovered/kept, unique runs, unique samples,
records found only there / also elsewhere, missing metadata (country, collection date, platform, library strategy, BioSample, BioProject),
direct-FASTQ vs SRA-route-only counts and download status; across repositories the unique runs/samples, duplicate records, overlap pairs,
and a `completeness` statement that says *which repositories* were searched exhaustively, which failed or were partial, which applicable ones were
not selected, and that this is not proof of global completeness (`global_completeness_claimed: false`). One repository searched exhaustively is
reported as exhaustive within that repository only.

**Filters** are applied in the adapter and re-checked once by a shared function (`local_filter_failure`) for every repository; what each repository
dropped, by reason (`collection_date_missing`, `collection_date_out_of_range`, `geography_no_country`, ...), is reported. The missing-date policy
(`date_filter.missing`) is shown only when a date range is set: without one, records with unknown dates are kept and the summary says so.

### DDBJ (unverified live)
`modules/ddbj_client.py` talks to DDBJ Search (`https://ddbj.nig.ac.jp/search/api`, `sra-run` and BioSample entries) following its public documentation.
It was **not** run against the live service (the host is blocked in the development sandbox); its parsing is covered by fixture tests only.
It fails explicitly on an unrecognised response, flags the service's 10,000-records-per-query cap as *incomplete*, and every endpoint/parameter name is
configurable under `adapters.ddbj`. Check it on your machine with `python validation/compare_repositories.py --probe-ddbj`. DDBJ run entries carry no
geography, so country/date/host come from one BioSample lookup per sample (capped by `adapters.ddbj.max_biosample_lookups`, default 20,000; the shortfall is reported).

## ENA vs NCBI SRA raw-read discovery (not identical; compared live on 2026-12-19)
Query: *A. baumannii*, WGS, Kenya + Ethiopia, exhaustive, country pre-filter on. Both sources returned **172 runs, the same 172 accessions**,
the same country (Ethiopia 159, Kenya 13), collection date, BioSample, BioProject, strain, platform, instrument model, layout and library fields. Differences:

| Aspect | ENA (`read_run` + sample/study lookups) | NCBI SRA (Entrez, ESearch/EFetch) |
|---|---|---|
| FASTQ links, byte sizes, md5 | yes (`fastq_ftp`, `fastq_bytes`, `fastq_md5`) | **none** in the metadata; FASTQ must be regenerated with the SRA Toolkit |
| Submission date | not provided | provided |
| Release date | date only | date and time; the dates differ between the catalogs (e.g. ERR12538507: ENA 2026-05-14, NCBI 2026-05-16) |
| `sample_id` (submitter's alias) | provided | not provided |
| Host / isolation source | slightly different coverage (ENA 135/156, NCBI 133/161 of 172 populated) | |
| Result-set size limits | paged; long accession `IN` lists must be sent in small batches behind some proxies (`search.ena_lookup_batch_size`) | ESearch returns 9,999 UIDs per query: large sets are split into `[PDAT]` day windows; a single day with more than 9,999 records stops with an error rather than truncating |
| Counting unit | one row per run | one UID per *experiment* (can hold several runs: 12 experiments gave 19 runs) |
| Entrez history (`usehistory=y`) | n/a | `ncbi_history: auto` tries it, and falls back to history-free UID paging if it is refused (this is what happened in the validation sandbox) |
| Country filter | server-side `country=` (optional) | BioSample `"<country>"[geo_loc_name]` (optional) |

Conclusion: the two sources agree on the same accession set for this query, but they are two catalogs; a run mirrored in only one of them,
or a different release clock, will make counts differ. Use `--read-source ENA` for direct FASTQ links, `--read-source NCBI` when you
need NCBI-side metadata, or leave both: the same run is then grouped as a duplicate by run accession (never deleted).

## Accession reconciliation (raw reads)
A search finds what a repository's index returns for the query. INSDC repositories mirror each other, but a run can be invisible to
another repository's search (ENA holds 85 of the 87 runs that NCBI SRA found alone, with blank `tax_id`, `country` and `scientific_name`).
After the searches, every run found in **exactly one** repository is looked up **by run accession** in every other applicable raw-read repository
(whether or not that repository was searched in this run), and one of three outcomes is stored per (run, repository):

| Outcome | Meaning |
|---|---|
| `found` | the repository has the run; its own metadata becomes a separate record (`discovery_method = reconciliation`) |
| `not_found` | the repository answered and has no such run |
| `could_not_check` | the repository could not be queried (blocked, timeout, unsupported). **Never** read as "no matching records" |

* Search results are never modified. Reconciliation records keep their own repository's metadata and accessions (experiment, study, BioSample, ...) and a
  note naming the run they were located from; every attempt is in `reports/reconciliation.tsv` and the `reconciliation` section of `retrieval_summary.json`.
* Only the accession asked for is accepted from a response, so other runs of the same BioSample are not pulled in or merged. Deduplication groups only identical run accessions or identical file checksums.
* The report separates: query-discovered records, reconciliation-discovered records, runs confirmed in several repositories (by the query itself vs completed by reconciliation), runs
  not located elsewhere (every other repository answered), runs only partly checked, and repositories that could not be checked (with the reason).
* A reconciled ENA copy with a direct FASTQ URL is preferred for download over an SRA-Toolkit-only copy, while both stay in the metadata.
* **Efficiency.** Lookups are batched where the repository supports it (ENA/NCBI: `batch_size` accessions per request; DDBJ has no batch endpoint, one request per run) and go through the
  client's paced, retrying `_get` (ENA 2 req/s, NCBI 3 req/s, `Retry-After` honoured). Answers are saved every `chunk_size` accessions, so a failure never loses earlier results. On resume, `found` answers are reused
  (their records are re-scoped to the new search), `not_found` answers for `cache_days` days, and `could_not_check` is always asked again. After `max_failed_chunks` consecutive failed chunks the repository is not asked again in that run.
  If anything could not be checked the summary says `RECONCILIATION INCOMPLETE` (`reconciliation.complete: false`, `completeness.reconciliation_complete: false`), with the reason.
* `--reconcile off` (or `reconciliation.enabled: false`) disables it; `reconciliation.max_accessions` bounds the lookups. Genome/assembly repositories are not reconciled (they already share INSDC accessions in deduplication).
* DDBJ lookup (`/entries/sra-run/{accession}`) is UNVERIFIED LIVE; if the host is unreachable every run is `could_not_check`.

## Optional expanded discovery (`--expand-discovery`, off by default)
Retrieves **other runs of the BioProjects and BioSamples** the search found (and the reconciliation located), from every raw-read repository, and classifies each locally:

| `match_status` | Rule |
|---|---|
| `confirmed` | every active organism/geography/filter criterion is present in the record and satisfied |
| `unconfirmed_missing_metadata` | nothing contradicts the query but an organism, country or date is missing |
| `taxonomy_relationship_unverified` | the record's TaxID differs from the query and the NCBI Taxonomy hierarchy could not be consulted (service down, unknown TaxID, `taxonomy.enabled: false`): neither confirmed nor called a conflict |
| `unconfirmed_broader_taxon` | the record's taxon is an ancestor of the queried one (e.g. the genus for a species query) |
| `conflicting_metadata` | the country contradicts the query, or both lineages are known and the record's taxon is neither the queried taxon nor a descendant of it |
| `outside_filters` | date, platform or library strategy fails the active filter |

A **descendant** of the queried taxon (a strain or subspecies) is *not* a conflict: with the hierarchy available it is `confirmed`, with a note in `match_detail`. Precedence when several apply: conflicting > outside_filters > unverified > broader > missing > confirmed.

Every record keeps `discovery_method` (`bioproject_expansion` / `biosample_expansion`) and `discovery_detail` (the seed run). Missing or conflicting metadata is **never** auto-confirmed;
such records stay in the metadata files, are marked `NOT_DOWNLOADED_UNCONFIRMED`, and are downloaded only with `expanded_discovery.download: all`. A record already found by the query is never overwritten.

**Caps are never silent.** For every expanded BioProject/BioSample the report gives the repository-reported total, the runs retrieved, the runs retained, the runs excluded by `max_runs`
and whether pagination completed (`expanded_discovery.run_counts`, `limits_per_accession`); a project over the cap (ENA is queried for cap+1 rows and its `count` endpoint is used for the total) or a sample inside a batch that went over it is named in `truncated`
and the retained records carry the cap in `discovery_detail`. When anything was truncated or could not be expanded the report states `NOT EXHAUSTIVE`, sets `exhaustive: false`
(also `completeness.expanded_discovery_exhaustive`) and the overall completeness statement says so; "exhaustive" is only claimed when pagination completed for every expanded project/sample.

## Download repair and HTTP retries
* **Invalid files are quarantined, not overwritten.** A finished file (or a previously downloaded run on resume) that fails size, md5 or FASTQ/gzip validation is renamed
  `<name>.invalid` (`.invalid.1`, ... never reusing a name) with a `<name>.invalid.json` note holding the original failure; the file is re-downloaded and only reported `DOWNLOADED` after the replacement validates.
  A fresh transfer that fails validation is kept as `<name>.part-invalid` and retried up to `download.max_verification_retries` times. If every attempt fails the run is `FAILED` and all bad copies remain.
  The failure and the repair appear in the run's result (`invalid_files`, `recovered_from_invalid`).
* **Resume.** Interrupted transfers resume from the `.part` file by HTTP Range (unchanged). On a restart `download.verify_on_resume` decides how files marked DOWNLOADED are re-checked: `checksum` (**default**: recomputes the md5 of every file and compares it with the recorded one),
  `size`, `exists`, or `none`. Trade-off: `size` costs one `stat()` per file and catches truncation and partial files, but **cannot see a same-size corruption** (flipped bits, bit rot,
  a bad copy); `checksum` reads every byte once (about 0.5 GB/s, i.e. ~20 min per TB on a local disk) and catches that too. Set it globally with `download.verify_on_resume`
  or for one run with `--verify-on-resume {none,exists,size,checksum}`. The run summary carries a `resume_verification` block (files verified by checksum, by size only, `content_not_verifiable`,
  mismatches, re-queued); in `size`, `exists` and `none` modes it states plainly that contents were not verified. A file with no recorded md5 cannot be checked by content and is reported as such, never as verified.
  For SRA-converted FASTQ the repository publishes no md5, so the recorded md5 is the one computed locally after conversion: it detects later damage, not a faulty conversion.
* **HTTP status handling** (`modules/http_retry.py`): 429 = exponential backoff, `Retry-After` (seconds or date) honoured up to `retry_after_max_seconds`, at most `max_429_retries`;
  403 = retried (`max_403_retries`) only when there is evidence it is transient: a `Retry-After`, an exhausted rate-limit header, rate-limit wording in the body, or an earlier success on the same host in this run;
  otherwise `retry_403_unverified` confirmation retries (default 1) and then a clear "access error". 401/404/410 and other 4xx fail at once; 408/5xx and network errors use the normal `max_retries`.
  Nothing here tries to get around authentication or an access restriction. Each run's result records the last HTTP status, the retry count and the final outcome (`http`).

## NCBI SRA download (SRA Toolkit)
For a run with no FASTQ link, the converter runs `prefetch` and `fasterq-dump` (v3.4.1 tested), compresses, validates and records the file.
Tested on `SRR26466682` (Kenya, *A. baumannii*): 5,164 reads, **equal to ENA's published read count**; a second run reused the file.

## NCBI Virus HTTP 500 for SARS-CoV-2 (diagnosed)
The Virus API has a ~20 s server-side query budget. SARS-CoV-2 has 9.2 million records: the unfiltered query answers in 8 to 12 s, but any request with
`filter.geo_location`, `filter.host` or `filter.complete_only` returns HTTP 500 at ~20 s, even with a one-day window. This is deterministic (not transient)
and not caused by the adapter. Date and RefSeq filters are fast. The adapter now retries once, then repeats the request *without* the heavy filters, applies
geography and completeness locally, and records that in the repository status (`succeeded_with_fallback`). Other repositories are never affected.

## Not implemented: GISAID
GISAID requires personal credentials obtained after identity verification and agreement to its Database Access Agreement,
which governs how data may be used and shared. Its published statements describe custom data feeds being terminated for
redistribution/terms violations. An automated downloader would have to log in as a person and could not guarantee
compliance with those terms, so none is provided. If you hold GISAID access, download from GISAID yourself and
import the metadata separately.

## Data-use
The pipeline records `data_use_terms` per record and keeps original repository metadata (`original_metadata.jsonl`).
Downloaded data stays under each repository's terms; this software grants no rights to redistribute it.

# Configuration

The YAML file is loaded by `--config` (default: `config.yaml`). CLI arguments
override corresponding YAML settings. NCBI credentials may be supplied using
`NCBI_EMAIL` and `NCBI_API_KEY`; environment values take precedence.

## Main settings

```yaml
ncbi:
  email: ""
  api_key: ""
  max_retries: 5

organism:
  names: ["Klebsiella pneumoniae"]
  taxids: []
  groups:                    # Optional user-defined reusable taxonomic groups
    enteric_bacteria:
      names: ["Escherichia coli", "Klebsiella pneumoniae"]
      taxids: []
  selected_groups: ["enteric_bacteria"]
  all_organisms: false

geography:
  continent: Africa
  countries: []            # Empty means all countries within that continent

search:
  sources: ["ENA", "NCBI"]
  discovery_mode: exhaustive # bounded or exhaustive
  ncbi_discovery_route: auto # auto, sra, or biosample_first
  ena_requests_per_second: 2
  ncbi_requests_per_second: null # 3/s without API key, 10/s with API key
  library_strategy: WGS
  library_layout: ANY      # ANY, PAIRED, SINGLE
  platforms: []            # Empty means all platforms
  sequencing_technologies: [] # SHORT_READ, LONG_READ, etc.
  instrument_platforms: [] # ILLUMINA, OXFORD_NANOPORE, PACBIO_SMRT, etc.
  instrument_models: []
  library_source: ""
  library_selection: ""
  max_results: null        # required for bounded mode; ignored by exhaustive mode
  cache_ttl_hours: 24      # use --refresh to bypass cached discovery results
  exclude_missing_fastq: false

filters:
  min_read_count: null
  max_read_count: null
  exclude_zero_reads: false
  min_read_length: null
  max_read_length: null
  min_file_size: null      # bytes
  max_file_size: null      # bytes
  collection_date_from: null
  collection_date_to: null
  submission_date_from: null
  submission_date_to: null
  release_date_from: null
  release_date_to: null
  update_date_from: null
  update_date_to: null

date_filter:
  field: collection         # collection, submission, release, update
  missing: exclude          # include or exclude when a date range is set

resources:                 # all optional; see docs/RESOURCES.md
  max_cpus: auto           # also --max-cpus / PIPELINE_MAX_CPUS
  max_memory: auto         # e.g. 32GB; --max-memory / PIPELINE_MAX_MEMORY
  max_processes: auto
  download_threads: auto
  threads_per_process: auto

download:
  threads: auto            # a number is honoured as written
  assumed_run_gb: 2        # disk preflight assumption for runs of unknown size
  batch_size: 50
  max_retries: 5
  connect_timeout_seconds: 30
  read_timeout_seconds: 600
  backoff_initial_seconds: 1
  backoff_max_seconds: 30
  max_429_retries: 6       # HTTP 429: exponential backoff, Retry-After honoured (capped by retry_after_max_seconds)
  max_403_retries: 3       # HTTP 403 retried only with evidence it is transient
  retry_403_unverified: 1  # confirmation retries for a 403 without such evidence (0 = fail at once)
  retry_after_max_seconds: 300
  max_verification_retries: 2   # re-download of a file failing checksum/size/FASTQ validation (bad copy kept as .invalid)
  verify_on_resume: checksum   # none | exists | size | checksum   (default checksum; per run: --verify-on-resume size)
  ncbi_fallback: true
  auto_approve: false      # require interactive confirmation or --yes
  skip_existing: true
  force_redownload: false
  retry_failed: false
  selected_runs: []
  select_runs_file: null
  conversion_threads: auto
  temp_dir: null
  sra_cache_dir: null
  prefetch_command: prefetch
  fasterq_command: fasterq-dump
  pigz_command: pigz
  gzip_command: gzip

output:
  base_dir: null           # null = default output root, outside the repository (see "Where output goes" in docs/INSTALL.md)
  log_dir: logs
  directory_structure: "{continent}/{country}/{organism}/FASTQ"
```

No platform or country limit is applied by default. `WGS` is the default
strategy; set `library_strategy` to an empty string/null to include all
strategies. All-organism search must be explicitly enabled. Set
`discovery_mode: bounded` and a positive `max_results` for a bounded search.
Exhaustive mode ignores `max_results` and retrieves all provider results. The
default configuration is exhaustive; the Africa profile is bounded to 1,000
records.

## CLI overrides

```bash
python pipeline.py --config config.yaml \
  --organism "Salmonella enterica" --continent Europe \
  --country France --platform Illumina --layout SINGLE \
  --max-results 50 --metadata-only
```

The bounded Africa / *Acinetobacter baumannii* profile is
`profiles/acinetobacter-africa.yaml`. Its settings include TaxID 470, both
repositories, WGS, all platforms and layouts, no date bounds, and a
1,000-run cap. Override that cap for a small preview with:

```bash
universal-wgs --config profiles/acinetobacter-africa.yaml \
  --max-results 5 --metadata-only --refresh
```

Override the profile's limit explicitly:

```bash
python pipeline.py search --config profiles/acinetobacter-africa.yaml \
  --exhaustive --refresh --metadata-only
```

`--exhaustive` cannot be combined with `--max-results`. NCBI ESearch supplies
a provider total and the report compares it with actual RunInfo records.
ENA's current Portal API response supplies no total-count header and rejects
nonzero `offset` values. Exhaustive ENA retrieval therefore uses the documented
`limit=0` response and streams records into SQLite checkpoint chunks until
HTTP EOF. The ENA provider total is reported as unknown; stream completion
confirms that the response was fully consumed, not that every record satisfies
local geography/metadata filters.

The profile's empty `countries` and platform lists mean all supported values
within Africa, not an unrestricted worldwide search. Country matching still
requires explicit structured sample-location metadata.

Repeat `--country`, `--organism`, `--taxid`, and `--platform` for multiple
selections. Geography filters use standardized country names.

Platform-family, sequencing-technology, instrument-platform, instrument-model,
library strategy/source/selection, and layout criteria are separate filters.
Unknown platform metadata is counted and reported separately. An absent
country list means all countries within the selected continent.

Collection, submission, release, and last-update dates are independent fields.
Use `--date-field` with `--start-date`/`--end-date` or a relative `--last`
interval such as `30d`, `6m`, or `2y`. Missing dates are excluded when a range
is active unless `--missing-date include` is supplied.

SRA fallback uses the configured local `prefetch`, `fasterq-dump`, and
`pigz`/`gzip` commands when ENA links are missing or fail validation. Configure
temporary and SRA-cache locations on storage with sufficient space; validated
temporary FASTQ data is removed, while the `.sra` archive and conversion logs
are retained.

ENA FASTQ transfers use separate connection and read timeouts. Failed requests
are retried up to `max_retries` with capped exponential backoff. An existing
`.part` is compared byte-for-byte with the same remote HTTP range before it is
used to resume; it is preserved as an audit copy. Resume requests are appended
only after a `206` response confirms the requested `Content-Range` and total
file size. If the server ignores range requests, a separate staging transfer
restarts safely. Staged data is checked against response/content length,
provider size and MD5, gzip integrity, and FASTQ structure before atomic
finalization.

Searches are snapshotted in SQLite and receive a search ID. The `preview`,
`metadata`, `download`, `resume`, `qc`, `report`, and `status` subcommands take
`--search-id`; `update` repeats a search while bypassing cached repository data.

Discovery progress is checkpointed per provider. NCBI stores its ESearch
history identifiers and RunInfo offset. ENA does not offer a reliable
nonzero-offset cursor: if its stream is interrupted, resume replays the query
from the beginning and skips records whose metadata was already committed,
avoiding duplicate database rows and repeated enrichment for completed chunks.
The ENA replay can repeat network transfer for the already-seen prefix. Each
provider result chunk and its checkpoint are committed together. Use
`python pipeline.py status --search-id SEARCH_ID` to inspect progress and
`python pipeline.py resume --search-id SEARCH_ID` to continue an interrupted
search. `COMPLETE`, `PARTIAL`, `INTERRUPTED`, `FAILED`, `INCOMPLETE`, and
`INCOMPLETE_LIMIT_REACHED` are distinct states. A cap-reached search is an
intentionally bounded sample; use a new `--refresh` search to change the cap.
Incomplete provider responses are not treated as exhaustion. A short nonempty
RunInfo page is committed immediately, and the cursor advances by the number of
valid rows actually returned. An empty response at a small `retmax` immediately
widenes the request at the same offset; if the wider request is also empty, the
client retries it before marking the search incomplete. Invalid responses include bounded
HTTP status, response headers, request offset/page size, and a raw body prefix
in the log. An empty page is never considered successful completion.

On explicit NCBI history-expiration errors, resume refreshes ESearch and replays
from offset zero because a new history session may have a different result
ordering. Existing accessions remain in SQLite, their completed enrichment is
reused, and uniqueness constraints prevent duplicate records. The provider is
marked complete only after the count of distinct stored run accessions matches
the current provider-reported total (or the configured bounded target).
HTTP 429 responses honor `Retry-After`, and temporary request failures use
exponential backoff. Rows returned beyond `retmax` are accepted only when they
do not exceed the provider-reported remaining total; the cursor advances by
the actual number of valid rows.

ENA and NCBI request rates can be changed with `search.ena_requests_per_second`
and `search.ncbi_requests_per_second`. Null NCBI rate uses 3 requests/s without
an API key and 10 requests/s when one is configured. Download concurrency is
bounded by `download.threads`; download tasks are submitted in groups controlled
by `--batch-size` (default 50).

Before a download, the pipeline writes or reuses a search-specific metadata
manifest, creates a download plan (`reports/download_plan_<search_id>.json`/`.csv`)
with known file-size estimates, staged partial bytes, unknown-size run count,
and free disk space, and requires interactive confirmation unless `--yes` or
`download.auto_approve: true` is deliberately configured.
Estimated storage is a lower bound when provider sizes are missing and does
not include SRA conversion scratch space. Review estimates and confirm scratch
storage before large SRA fallback operations.

Output directory organization can be customized via `output.directory_structure`
or `--organize-by` / `--directory-template` using presets (`default`,
`continent_country_organism`, `flat`, `organism`, `country`, `platform`,
`bioproject`, `run`) or custom templates such as
`"{organism}/{country}/{platform_family}/{run_accession}"`. Both direct ENA
downloads and NCBI SRA conversions use the same configured directory template.

Additional CLI overrides include `--sources` / `--source`, `--ncbi-route`,
`--ena-rate`, `--ncbi-rate`, `--cache-ttl-hours`, `--exclude-missing-fastq`,
`--min-read-count`, `--max-read-count`, `--exclude-zero-reads`,
`--min-read-length`, `--max-read-length`, `--min-file-size`, `--max-file-size`,
`--select-run`, `--select-runs-file`, `--interactive-select`, `--retry-failed`,
`--skip-existing` / `--no-skip-existing`, `--force-redownload`, `--plan-only` /
`--dry-run`, `--threads`, `--batch-size`, `--max-retries`, `--connect-timeout`,
`--read-timeout`, `--backoff-initial`, `--backoff-max`, `--temp-dir`,
`--sra-cache-dir`, `--conversion-threads`, `--ncbi-fallback` /
`--no-ncbi-fallback`, `--latest`, and `validate`.

Provider page ingestion and final reconciliation are SQLite-backed. Download
submission is batched, but final filtering, search snapshots, and current CSV/
JSON/XLSX exports still materialize the canonical result set. Memory during
final processing therefore grows with result count; extremely large searches
may require more RAM than page retrieval alone.

## Resources
Concurrency and memory are detected automatically with a safety margin and can be limited with `--max-cpus`,
`--max-memory`, `--max-processes`, `--download-threads` and `--threads-per-process` (or the matching `PIPELINE_*`
environment variables or the `resources:` section). Precedence: CLI, environment, config, automatic.
Details and example allocations: [docs/RESOURCES.md](docs/RESOURCES.md).

## Repositories (`genomes`)
```yaml
repositories: [all]          # all | auto | ncbi_datasets, ncbi_virus, pathoplexus, bvbrc, ena, ncbi_sra, ddbj | reads (= ena + ncbi_sra + ddbj)
repository_priority: [NCBI_Virus, NCBI_Datasets, Pathoplexus, BV-BRC, ENA, NCBI_SRA, DDBJ]   # preferred duplicate (a direct FASTQ URL wins first)
adapters:
  ddbj: {base_url: "https://ddbj.nig.ac.jp/search/api", max_biosample_lookups: 20000}      # unverified live; see docs/REPOSITORIES.md
```
`search.sources` belongs to the legacy `search` command; `genomes` chooses raw-read repositories with `repositories:` / `--repository` / `--read-source`.

## Reconciliation and expanded discovery (`genomes`, raw reads)
```yaml
reconciliation:            # on by default; --reconcile on|off
  enabled: true
  repositories: auto       # or a list of repository names
  max_accessions: null
  batch_size: 40
  chunk_size: 400          # results are saved after every chunk
  cache_days: 7            # reuse "not_found" answers on resume (found is always reused; could_not_check never)
  max_failed_chunks: 2     # consecutive failed chunks before a repository is given up for this run
taxonomy:
  enabled: true            # NCBI Taxonomy hierarchy for expanded-discovery match_status (cached per output folder)
expanded_discovery:        # OPTIONAL, off by default; --expand-discovery
  enabled: false
  scope: [bioproject, biosample]
  max_runs: 2000
  download: confirmed      # confirmed | all
```
Reconciliation looks every run found in only one repository up, by accession, in the other applicable raw-read repositories and
keeps the answer apart from the search results (`reports/reconciliation.tsv`, `discovery_method = reconciliation`).
Expanded discovery retrieves other runs of the BioProjects/BioSamples that were found and classifies them locally
(`match_status`); see [docs/REPOSITORIES.md](docs/REPOSITORIES.md).

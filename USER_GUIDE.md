# User Guide

Run commands from the `pipeline/` directory. After installation, use
`seqharvest` (alias `universal-wgs`), `python -m pipeline`, or `python pipeline.py`. Searches export a preview and
metadata but do not download files unless `--download` is given.

## Africa / Acinetobacter profile

The included `profiles/acinetobacter-africa.yaml` selects *Acinetobacter
baumannii* (TaxID 470), all supported African countries, both ENA and NCBI,
WGS, any layout, and all reported sequencing platforms. It has no date bounds
and sets `max_results: 1000` to avoid an accidental unbounded first search.
The cap limits provider retrieval and the final unique canonical result set;
it does not promise that 1,000 matching records exist.

Use a smaller cap for an initial metadata-only preview:

```bash
universal-wgs --config profiles/acinetobacter-africa.yaml \
  --max-results 5 --metadata-only --refresh
```

To use the configured 1,000-run cap, omit the CLI override. The cap can be
changed in the profile or overridden with `--max-results N`. Do not set it to
null for a large search without checking available disk, memory, and provider
rate limits. This profile filters by structured collection geography; unknown
country values are not guessed as African.

## Search examples

```bash
# All countries in Africa, for one bacterial species
python pipeline.py --organism "Acinetobacter baumannii" --continent Africa --metadata-only

# A single country, with no continent restriction
python pipeline.py --organism "Klebsiella pneumoniae" --country Ethiopia --metadata-only

# Multiple countries/platforms
python pipeline.py --organism "Escherichia coli" --country Kenya --country Uganda \
  --platform Illumina --layout PAIRED --metadata-only

# Exact taxonomic identifier instead of a name
python pipeline.py --taxid 470 --platform Illumina --metadata-only
```

Date filters are independent. `collection`, `submission`, `release`, and
`update` only inspect their corresponding metadata field:

```bash
python pipeline.py search --organism "Escherichia coli" \
  --date-field collection --start-date 2020-01-01 --end-date 2022-12-31
python pipeline.py search --organism "Escherichia coli" \
  --date-field release --last 6m --metadata-only
```

`--last` accepts a positive integer followed by `d`, `m`, or `y` (for example
`30d`, `6m`, or `2y`). If a date interval is active, missing dates are excluded
by default; use `--missing-date include` to retain runs without that date.

## Requested workflow examples

These commands preview matching runs, then download only after confirmation:

```bash
# Download African Acinetobacter baumannii Illumina WGS runs
python pipeline.py --organism "Acinetobacter baumannii" --continent Africa \
  --platform Illumina --layout PAIRED --download

# Download Ethiopian Acinetobacter baumannii WGS runs
python pipeline.py --organism "Acinetobacter baumannii" --country Ethiopia --download

# Download African Klebsiella pneumoniae WGS runs
python pipeline.py --organism "Klebsiella pneumoniae" --continent Africa --download

# Download Illumina WGS runs for a selected organism
python pipeline.py --organism "Salmonella enterica" --platform Illumina --download

# Download a selected platform from a selected country
python pipeline.py --organism "Escherichia coli" --country Kenya \
  --platform Oxford_Nanopore --download
```

Organism names are resolved through NCBI Taxonomy. Supply repeated
`--organism` or `--taxid` flags for multiple organisms. An unrestricted
organism search is deliberately opt-in:

```bash
python pipeline.py --all-organisms --max-results 100 --metadata-only
```

Reusable groups may be added to `organism.groups` in the YAML configuration,
then selected with `--taxonomic-group GROUP_NAME`. Each group may contain
multiple `names` and `taxids`.

## Review and download

Review the terminal preview and exported metadata first. Start downloads only
after review, or inspect the generated plan without transferring files using
`--plan-only` (`--dry-run`):

```bash
python pipeline.py --organism "Escherichia coli" --country Ethiopia \
  --max-results 10 --download --plan-only
python pipeline.py --organism "Escherichia coli" --country Ethiopia \
  --max-results 10 --download
```

The command asks for confirmation in an interactive terminal. For a reviewed
automated job, add `--yes` (or set `download.auto_approve: true`). To download
only selected runs, repeat `--select-run RUN_ACCESSION`, pass a list/CSV/TSV
via `--select-runs-file PATH`, or use `--interactive-select` to choose rows
from the preview. Use `--retry-failed` to download only failed/pending runs,
`--force-redownload` to replace previously downloaded runs, and `--organize-by`
(e.g. `flat`, `organism`, `platform`, `bioproject`, `run`, or a template like
`"{organism}/{country}/FASTQ"`) to customize output folders. The downloader
records each run as `downloaded`, `failed`, or `unavailable`; an accession alone
is never treated as a successful download. If enabled, missing or failed ENA
links fall back to NCBI SRA conversion using `prefetch` and `fasterq-dump`;
validated temporary FASTQ files are removed, but the SRA archive and conversion
logs are retained. Search results are cached for the configured
`cache_ttl_hours`; use `--refresh` to request repository updates.

Each search gets a persistent ID in `database/runs.sqlite`. Use the printed ID
(or `--latest` for the most recent saved search) with `preview`, `metadata`,
`download`, `resume`, `validate`, `qc`, `report`, or `status`. `update` repeats
repository discovery while bypassing the search cache, and `config` prints the
effective YAML configuration. `validate` audits local FASTQ files for existence,
size, MD5 checksums, gzip integrity, FASTQ record syntax, and paired-end mate
parity, writing `reports/validation_report_<search_id>.csv`/`.json`.

If discovery is interrupted before a final search snapshot is written, inspect
and resume that same search ID:

```bash
python pipeline.py status --search-id SEARCH_ID
python pipeline.py resume --search-id SEARCH_ID
```

Committed provider pages remain in SQLite, and completed providers are skipped.
`INCOMPLETE_LIMIT_REACHED` means the requested provider cap was reached, not
that discovery was interrupted; increase the cap in a new search with
`--refresh`. If a completed search snapshot already exists, `resume` applies
to its download workflow instead.

## Output layout

```text
<output>/
├── Africa/<Country>/<Organism>/FASTQ/
├── metadata/
│   ├── all_runs_metadata.csv
│   ├── all_runs_metadata.tsv
│   ├── all_runs_metadata.json
│   ├── all_runs_metadata.xlsx
│   └── by_country/<Continent>/<Country>/
├── reports/
│   ├── qc_summary.csv
│   ├── qc_summary.json
│   ├── reproducibility.json
│   ├── potential_biosample_duplicates.csv
│   └── download_log.csv
├── database/runs.sqlite
└── logs/
```

The database keeps status-history events (`DISCOVERED`, `METADATA_RETRIEVED`,
`FASTQ_AVAILABLE`, `DOWNLOADING`, `DOWNLOADED`, `VALIDATED`, `FAILED`, and
`EXCLUDED`) so failures and exclusions remain auditable.
Different run accessions remain separate records even when they share a
BioSample; such relationships are reported as possible duplicates, not
silently collapsed.

If sample collection country cannot be resolved from structured location
metadata, files and metadata use `Unknown_Country` (and `Unknown_Continent`).
The pipeline does not infer a sample location from a sequencing center,
submitter institution, title, or abstract.

## Practical run size

Use `--max-results` to test a small search and inspect download behavior before
launching larger jobs. No result cap is applied unless configured. Respect
ENA/NCBI usage policies and available storage/bandwidth.

The cap is applied during provider retrieval, not just after discovery:
ENA pagination and NCBI RunInfo retrieval each request no more than the
configured number of runs, and metadata enrichment is limited to those
retrieved runs. The provider-capped candidates are reconciled by run accession
and interleaved before local filters run; the same maximum is then applied to
matching unique canonical runs. A run shared by ENA and NCBI appears once;
separate run accessions remain separate even when they share a BioSample.
Provider overlap and local filters can result in fewer than the requested
maximum. It is intentionally a bounded sample, not a complete search. Provider
records/pages/API-request counts and possible truncation are included in the
persisted search snapshot.

Provider pages are ingested incrementally and reconciled from SQLite by run
accession. The existing downstream filtering and export APIs still materialize
the final canonical result set, so unbounded searches may use substantial
memory. Synthetic 10k/50k/100k timings and memory measurements are recorded in
[docs/VALIDATION.md](docs/VALIDATION.md).

When both repositories are selected, unique runs are ordered by deterministic
provider interleaving. The first provider is derived from a stable hash of the
query, so repeated searches preserve ordering without always giving the same
repository the first slot. Shared-accession runs appear once and retain
metadata and source attribution from both providers.

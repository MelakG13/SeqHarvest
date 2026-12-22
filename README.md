# SeqHarvest

SeqHarvest retrieves **genomes, assemblies and raw sequencing reads** (plus standardized metadata) for **any organism**
(bacteria, viruses, fungi, parasites, other taxa) from public repositories, filtered by taxonomy, geography (global, continent, UN region or country),
collection / submission / update dates, platform, library strategy and more. The same configuration,
metadata schema and filtering rules apply to genomes and raw reads.

| Data | Repositories (independent adapters) |
|---|---|
| Genomes / assemblies | NCBI Datasets (GenBank, RefSeq), NCBI Virus, Pathoplexus, BV-BRC |
| Raw reads | ENA, NCBI SRA, DDBJ (`--repository all` searches all three; FASTQ download, SRA-Toolkit route) |
| Not implemented | GISAID – requires personal credentials and a Database Access Agreement that restricts redistribution; see [docs/REPOSITORIES.md](docs/REPOSITORIES.md) |

Africa and *Acinetobacter baumannii* were the first validation case, not a design limit: nothing in the
core logic is tied to a pathogen, country or region, and the default scope is **global**.

## Install

```bash
python -m venv .venv && source .venv/bin/activate
pip install .            # or: pip install -r requirements.txt
export NCBI_EMAIL="you@example.org"      # recommended by NCBI
export NCBI_API_KEY="..."                # optional; never put keys in YAML or Git
```
Raw-read conversion from SRA needs the [SRA Toolkit](https://github.com/ncbi/sra-tools) (`prefetch`, `fasterq-dump`).
**Output location:** results are written outside the repository (default: a `pipeline_output` folder next to the checkout, or `--output-dir` / `PIPELINE_OUTPUT_DIR`); see [docs/INSTALL.md](docs/INSTALL.md#where-output-goes).

Containers (Docker, Apptainer) and Nextflow: see [docs/NEXTFLOW.md](docs/NEXTFLOW.md). Details: [docs/INSTALL.md](docs/INSTALL.md).

## Use

```bash
# 1. See what would be asked of each repository (remote vs local filters) and the counts; nothing is written:
python pipeline.py genomes --organism "Klebsiella pneumoniae" --country Ethiopia --dry-run

# 2. Metadata only (standardized TSV/CSV/JSONL, duplicate report):
python pipeline.py genomes --organism "Escherichia coli" --continent Europe --metadata-only --max-results 200

# 3. Download (preferred representative of each duplicate group; nothing is deleted):
python pipeline.py genomes --taxid 2697049 --country Japan --country India --collection-start 2022-01 --yes

# Raw reads use the same flags:
python pipeline.py genomes --organism "Acinetobacter baumannii" --continent Africa \
    --data-type raw_reads --repository all --library-strategy WGS --platform ILLUMINA --metadata-only
```
`--global` means no geographic restriction. `--config file.yaml` accepts every option; command-line flags win.
The original read-discovery CLI (`search / preview / download / resume / validate / report`) still works unchanged: `python pipeline.py --help`.

### Working commands (copy, run, check the printed "Repository status")

```bash
# Genomes and assemblies, one species, one country, small and bounded:
python pipeline.py genomes --organism "Klebsiella pneumoniae" --country Ethiopia --data-type genome --data-type assembly --max-results 10 --metadata-only
# ... and download them:
python pipeline.py genomes --organism "Klebsiella pneumoniae" --country Ethiopia --data-type genome --data-type assembly --max-results 10 --yes
# Raw reads, ENA source (direct FASTQ links), Illumina WGS, a continent and a time window; discovery only:
python pipeline.py genomes --organism "Escherichia coli" --continent Europe --collection-start 2022-01 --collection-end 2022-12 \
    --data-type raw_reads --repository ena --library-strategy WGS --platform ILLUMINA --max-results 30 --metadata-only
# Download exactly one run (here through NCBI SRA + SRA Toolkit; use --repository ena for FASTQ links):
python pipeline.py genomes --organism "Acinetobacter baumannii" --country Kenya --data-type raw_reads --repository ncbi_sra \
    --library-strategy WGS --accession SRR26466682 --yes
```

### Example configurations (`profiles/`, each one loads with `--config` and can be overridden by flags)

| File | Pathogen | Scope |
|---|---|---|
| `bacteria-europe-2022.yaml` | *Salmonella enterica*, genomes + reads | continent + collection-year window, bounded |
| `virus-un-region.yaml` | Dengue virus | UN sub-region, explicit missing-country policy |
| `global-exhaustive-census.yaml` | Measles virus | worldwide, **exhaustive** |
| `reads-multi-country.yaml` | *K. pneumoniae* (taxid, any rank) | three countries, ENA + NCBI, long-read platforms |
| `pathogen-panel.yaml` | bacteria / viruses / parasites / fungi groups | global raw reads |
| `acinetobacter-africa.yaml` | *A. baumannii* | the original validation case only |

### Bounded or exhaustive: what a run promises

| Term | Meaning |
|---|---|
| **Exhaustive** (default; no `--max-results`) | every record the repositories return is paged through. A repository that cannot finish is reported `failed` / `failed_partial`; the result is never silently shortened. |
| **Bounded** (`--max-results N`) | stops after N records *per repository*, in the order the repository supplies. A quick sample, **not a census**; the run prints a warning and `retrieval_summary.json` says `"complete": false`. |
| Max records inspected | bounded read searches with a geography filter inspect up to `search.bounded_overfetch` × N candidates before the local country/date re-check (default 5×). |
| Search pagination limits | Entrez returns 9,999 UIDs per query: handled by `[PDAT]` day windows (a day with more than 9,999 records stops with an error, it is never cut). ENA, NCBI Datasets, Pathoplexus and BV-BRC are paged to the end. |
| Bounded exploratory searches | use `--max-results` with `--metadata-only` first to see what a query looks like, then drop it. |

### Millions of records, interruptions, restarts
Every record is written to `<output>/database/records.sqlite` as it is discovered (WAL mode); outputs are streamed from it, so memory does not grow
with the number of records (tested: 1,000,000 records inserted in 14 s with a 39 MB peak; grouping 500,000 duplicate pairs in 42 s with a 0.5 GB peak).
If a run is stopped, run the **same command** again: finished downloads are skipped (files missing on disk are fetched again), failed ones are retried.
Before downloading, the free disk space is compared with the estimated size and the run refuses to start if it would not fit (`download.min_free_gb`, default 1).

### Missing geography
With a country, region or continent filter, records that have **no usable country** are excluded by default. Set `geography.missing: include` (YAML) to keep
them; repositories that filter countries on their own server (e.g. NCBI Virus, Pathoplexus) cannot return such records and say so in the filter plan.

### Access restrictions
Open data only; restricted-use Pathoplexus records are never downloaded, no credentials are stored or bypassed, GISAID is not implemented.
Per-repository details: [docs/REPOSITORIES.md](docs/REPOSITORIES.md#access-restrictions-and-data-use-terms).

## What you get

```
<output>/metadata/standardized_metadata.{tsv,csv}   one schema for every repository and data type
<output>/metadata/original_metadata.jsonl           untouched repository records
<output>/reports/retrieval_summary.json             counts by repository/country/year/status, repository errors
<output>/reports/deduplication_decisions.tsv        why each record was grouped, which one was preferred
<output>/reports/failed_downloads.tsv               every failure with its reason - nothing is skipped silently
<output>/reports/reconciliation.tsv                 accession lookups in the other repositories: found / not_found / could_not_check
<output>/genomes/<repository>/<country>/...         FASTA (validated)
<output>/raw_reads/<continent>/<country>/<organism>/FASTQ/...
```

## Design rules

* **Remote filters are only a pre-filter.** Everything the repository cannot guarantee (collection dates, normalized
  country, missing-date policy) is re-checked locally so repositories give consistent answers.
* **Partial dates** (`2019`, `2019-05`) are intervals; records with missing dates are excluded unless `date_filter.missing: include`.
* **Duplicates are grouped, never deleted.** Genomes: shared accession / assembly pair / identical file checksum / exact or
  normalized sequence hash. Raw reads: run accession or file checksum only - never metadata similarity. Which copy is downloaded is
  configurable with `repository_priority`.
* **Downloads are verified** (md5 + size for FASTQ, FASTA validity + length for genomes), resumable, retried with backoff
  (HTTP 429 with `Retry-After`; 403 only on evidence it is transient). A file that fails validation is kept as `.invalid` and re-downloaded.
* **One repository's search is not a census.** Runs found in only one repository are looked up by accession in the others
  (`reconciliation`); an unreachable repository is reported as "could not be checked", never as "no match". Related BioProject/BioSample
  runs can be added with the optional `--expand-discovery`, classified locally and never auto-confirmed.
* **Access rules are respected.** Restricted Pathoplexus data is never downloaded; no authentication is bypassed.

## Documentation

[Install](docs/INSTALL.md) · [User guide](USER_GUIDE.md) · [Data sources](DATABASES.md) · [Genome retrieval](docs/GENOMES.md) ·
[Repositories & limits](docs/REPOSITORIES.md) · [Resources](docs/RESOURCES.md) · [Nextflow / containers](docs/NEXTFLOW.md) ·
[Developer guide](docs/DEVELOPER.md) · [Validation results](docs/VALIDATION.md) · [Changelog](CHANGELOG.md) ·
[Contributing](CONTRIBUTING.md)

## License and citation

MIT ([LICENSE](LICENSE)); cite via [CITATION.cff](CITATION.cff). Data retrieved from public repositories remains
subject to each repository's terms and data-use policies.

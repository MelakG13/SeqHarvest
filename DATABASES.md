# Data sources

## ENA Portal API

The pipeline queries the ENA `read_run` result set for public run metadata and
repository-provided FASTQ URLs, checksums, and file sizes. Queries are
paginated; sample and study accessions are batch-enriched from their respective
result sets. ENA is the direct-download source when FASTQ links are available.

## NCBI SRA

NCBI E-utilities resolves scientific names and synonyms in Taxonomy and
queries public SRA RunInfo with history-based pagination. Batched SRA XML
enrichment retrieves experiment, BioSample, BioProject, run, publication-link,
and available FASTQ file metadata. An NCBI contact email is recommended; an
API key is optional. NCBI and ENA records are reconciled by run accession.
BioSample and BioProject accessions remain separate identifiers.

The SQLite database also records reproducible searches and run snapshots,
repository-accession mappings, possible same-BioSample run relationships, and
a physical FASTQ manifest. Distinct run accessions are never merged just
because they share a BioSample; those relationships are reported in
`potential_biosample_duplicates.csv`. A validated physical FASTQ may be
associated with multiple run records when its checksum (preferred) or
normalized URL identifies the same file.

The Africa / *Acinetobacter baumannii* YAML preset is a query profile only. It
does not create a separate database schema or alter existing database files;
its default output is `results/acinetobacter-africa/`.

Each search snapshot contains `discovery_run` diagnostics: the requested
maximum, provider record and page counts, API request counts, duplicate run
records reconciled, unique canonical records returned, metadata-enrichment
failures, provider truncation indicators, and whether results came from cache.
An interrupted provider call raises before the pipeline writes a new search
cache entry or search snapshot.

Discovery checkpoints and staged provider records are persisted in SQLite
tables:

- `discovery_searches` stores the search ID, original query/configuration,
  aggregate state, and error.
- `discovery_provider_checkpoints` stores one provider's search parameters,
  cursor, retrieved/processed counts, last successful page, state, and error.
- `discovery_provider_pages` and `discovery_attempt_pages` store each committed
  page and its retrieved-row count so replayed page commits do not inflate
  checkpoint totals.
- `discovery_records` stores normalized provider-specific metadata, keyed by
  `(search_id, run_accession, provider)`.
- `ncbi_biosamples`, `ncbi_sra_uids`, and `ncbi_biosample_runs` stage
  BioSample-first NCBI discovery batches (`biosample_search` →
  `biosample_linking` → `sra_fetch`) so geographically targeted NCBI queries
  can checkpoint and resume across every stage.

Each provider page writes its records and checkpoint cursor in one transaction,
so a failed insert cannot advance the cursor without preserving its records.
Repeated page writes are idempotent. ENA resumes from its saved offset.
NCBI resumes with persisted `WebEnv`/`QueryKey` and `retstart`; if NCBI history
expires, discovery re-runs ESearch and continues from the last committed
offset. That fallback cannot guarantee identical ordering if the provider
result set changes. Completed providers are skipped during resume.
`INCOMPLETE_LIMIT_REACHED` is a bounded sample, not a complete search, and is
not extended by `resume`; a larger cap requires a new refreshed search.

Provider metadata is inserted incrementally and reconciled from SQLite one
accession at a time. The current public pipeline still materializes the final
canonical list for downstream filters, snapshots, and reports. The benchmark
measurements in [LIVE_VALIDATION.md](./LIVE_VALIDATION.md) therefore show
in-memory output scaling and are not a constant-memory guarantee.

Combined results are selected through deterministic alternating ENA/NCBI
queues after run-accession reconciliation. Query hashing chooses the starting
provider reproducibly. Snapshot diagnostics report unique canonical runs
contributed by each source and source memberships represented in the final
selection.

When ENA FASTQ URLs are missing or fail, optional NCBI conversion uses
`prefetch` and `fasterq-dump`, then compresses and validates the output. The
SRA archive, conversion log, and run status history are retained. The fallback
does not assume every ENA/NCBI run has a direct ENA FASTQ URL.

ENA `first_public` and NCBI `ReleaseDate` are retained as release dates and are
not misrepresented as submission dates. A submission-date filter only applies
when a repository explicitly provides a submission-date field.

## Geography and taxonomy

Scientific names, synonyms, genera/species, TaxIDs, and user-defined taxonomic
groups resolve through NCBI Taxonomy. Continent and country names are
normalized using `country-converter`, `pycountry`, and ISO continent codes from
`pycountry-convert`.
Sample collection geography is taken from structured fields (for example
ENA's `country` or NCBI/INSDC `geo_loc_name`). Institution and sequencing
center locations are not used as proxies. Unresolvable country data is
preserved as unknown, not guessed.

## Usage policies

Use a valid NCBI contact email, optionally supply an API key to increase the
permitted request rate, and avoid unnecessary repeated requests. Download only
public files, follow repository terms, and plan storage and network capacity.

## Database citations

- NCBI Sequence Read Archive: Leinonen R et al. *Nucleic Acids Research* (2011), 39:D19-D21.
- European Nucleotide Archive: Burgin J et al. *Nucleic Acids Research* (2023), 51:D121-D125.
- NCBI E-utilities: use and cite according to the NCBI Handbook and current usage guidance.

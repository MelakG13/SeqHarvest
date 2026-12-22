# Troubleshooting

| Symptom | Likely cause and action |
|---|---|
| NCBI requests are slow or rate-limited | Configure `NCBI_EMAIL`; an API key is optional and increases the allowed request rate. |
| Organism cannot be resolved | Check the scientific name or provide its NCBI TaxID. |
| ENA returns an HTTP/API error | Check network access, query filters, and ENA API availability; inspect the log for the response. |
| Country filter returns no matches | Country filtering uses collection-location metadata, not submitter or sequencing-center location. Inspect raw `country`/`geo_loc_name` fields. |
| Runs have `Unknown_Country` | Repository collection geography is missing or not recognized. Do not infer it from institution metadata. |
| FASTQ marked unavailable | Check that `download.ncbi_fallback` is enabled and `prefetch`/`fasterq-dump` are on `PATH`; some SRA records are restricted or unavailable. |
| SRA conversion fails | Inspect `logs/sra_conversion/<RUN>.log`; verify `prefetch` configuration, storage space, and the configured temporary/cache directories. |
| Download failed checksum or size check | Keep the failed record and error in the download report; verify available disk space and rerun after resolving the cause. |
| Partial download after interruption | Rerun the same selection; `.part` files support HTTP range resume where the server honors it. SRA archives remain cached for conversion retries. |
| XLSX export unavailable | Install dependencies with `pip install -r requirements.txt`; CSV/TSV/JSON exports remain available. |
| More matches than expected | Check `search.library_strategy`, platform/layout selections, and `max_results`; defaults are visible in the generated reproducibility record. |
| Discovery stopped with `INTERRUPTED` or `PARTIAL` | Inspect `status --search-id SEARCH_ID`, then run `resume --search-id SEARCH_ID`. Committed provider pages are retained. |
| NCBI RunInfo returns fewer rows than `retmax`, or rows without a `Run` accession | Valid short pages are committed immediately and advance only by the returned row count. An empty page at a small `retmax` retries immediately at the same offset with a wider `retmax`; if still empty/malformed, the search remains `INCOMPLETE` without advancing. Logs include bounded HTTP status, response headers, request offset/page size, and raw body prefix. Only an explicit history-expiration error causes a fresh ESearch; resume then replays from offset zero, reuses committed accessions/enrichment, and avoids applying the old offset to a potentially reordered result set. Run `python pipeline.py resume --config profiles/acinetobacter-africa.yaml --search-id SEARCH_ID --metadata-only`. |
| Discovery status is `INCOMPLETE_LIMIT_REACHED` | The configured bounded sample was reached; this is not a resumable interruption. Start a new `--refresh` search with a larger `--max-results` value if needed. |
| Resume repeats or misses records after a long interruption | ENA offsets are not reliable, so ENA resume replays the query and skips committed records. If NCBI history expires, the query is replayed from offset zero; SQLite accession uniqueness prevents duplicate rows and completed metadata enrichment is reused. A persistent invalid/empty RunInfo response remains incomplete rather than advancing over an unverified position. |
| Large search uses substantial memory | Provider pages are staged and reconciled incrementally, but the current filter/export workflow materializes the final canonical results. Use a smaller `--max-results` cap when practical. |
| `seqharvest` (or `universal-wgs`) command is not found | Activate the virtual environment where the project was installed, or run `python pipeline.py --help` from the `pipeline/` directory. |
| Africa profile file is not found | Run from the `pipeline/` directory and pass `--config profiles/acinetobacter-africa.yaml`; after a virtual-environment install, pass `--config "$VIRTUAL_ENV/share/universal-pathogen-wgs/profiles/acinetobacter-africa.yaml"`. |
| Africa profile returns fewer records than requested | The cap is an upper bound on unique matching runs. Geographic filtering requires structured collection-country metadata; unknown locations are retained as unknown and are not assumed to be African. |

Logs are written under the configured output's `logs/` directory. Persistent
run metadata and download states are in `database/runs.sqlite`.

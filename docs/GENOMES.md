# Genome / assembly retrieval (`pipeline.py genomes`)

```bash
# any pathogen, any place; nothing is hard-coded
python pipeline.py genomes --organism "Measles morbillivirus" --global --metadata-only
python pipeline.py genomes --organism "Klebsiella pneumoniae" --country Ethiopia --country Kenya --data-type assembly --refseq-only
python pipeline.py genomes --taxid 2 --region "Eastern Africa" --collection-start 2015-01-01 --dry-run   # all bacteria
python pipeline.py genomes --config config.yaml --yes                                                    # config-driven
```
Steps: search (per repository) -> standardized metadata -> duplicate grouping -> reports -> download (only with `--yes`).
`--dry-run` writes nothing; `--metadata-only` writes metadata and reports only.

Outputs under `output.base_dir`: `metadata/standardized_metadata.{tsv,csv}`, `metadata/original_metadata.jsonl`,
`reports/retrieval_summary.json`, `reports/deduplication_decisions.tsv`, `reports/failed_downloads.tsv`,
`genomes/<repository>/<country>/<accession>.fna.gz`.

Duplicates (GenBank/RefSeq pairs, same INSDC accession across repositories, identical files, same BioSample + length) are
grouped, never deleted; by default only the preferred representative is downloaded (`--include-duplicates` for all).
Failures are never skipped silently: they are listed in `failed_downloads.tsv` and the exit code is 1. Re-running resumes:
verified files are not downloaded again, `.part` files resume with HTTP Range, and size/MD5/FASTA-length checks run on every file.
Raw reads: use `search` / `download` (ENA + NCBI SRA).

## Large geographic searches (a continent) for raw reads
By default an exhaustive search does not ask ENA to filter by country: it retrieves every run of the organism and filters locally (complete, but it can be tens of thousands of rows). For a continent or a long country list add
`--ena-country-prefilter true`: ENA then returns only runs whose country field matches, in groups of `--country-chunk-size` countries (default 6) that are retried independently. Trade-off: runs for which ENA holds no country are not seen (with `false` they are only found if a publication-evidence file assigns them).

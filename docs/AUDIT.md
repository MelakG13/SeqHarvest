# Second audit (2026-12-18, updated after the final development / QA phase 2026-12-19)

Method: AST import graph (no cycles), pyflakes, a search of code / tests / benchmarks / docs / entry points for every module, a
clean-virtualenv install of the declared dependencies, the user's 154 existing tests plus the new ones (261 pass, 1 skipped offline).

| Area | Finding | Action / status |
|---|---|---|
| Filtering logic inside the CLI | `_filter_records` and its helpers lived in `pipeline.py`; `adapters/reads.py` imported them lazily from the CLI module | **Fixed.** Moved to `modules/record_filters.py` (depends only on `modules/geography.py`). `pipeline.py` and the adapter import it; names the existing tests use are re-exported from `pipeline.py` |
| Circular dependencies | none (checked on the import graph) | - |
| Unused imports | `copy`, a geography import in `pipeline.py`, two in `discovery.py` | removed. The pyflakes "undefined name" near `discovered_records` is a false positive (a generator consumed before `del`) |
| Unused legacy modules | `modules/searcher.py`, `validator.py`, `metadata_curator.py`, `reporter.py`, `african_countries.py`, `downloader.py`: **no importer anywhere** (code, tests, benchmarks, docs, entry points). `african_countries.py` was imported only by the other legacy modules. They hard-code TaxID 470 and African country lists | **Verified obsolete, not deleted.** The suite passes with all six moved to `_to_delete/` (done in the working copy, so the verification is real). On your disk they stay in place until you run `bash cleanup_review.sh --legacy-modules` (dry run) and then `--apply`, which moves them to `_to_delete/` |
| Modules kept | `checkpoint.py` (imported by `modules/__init__.py`), `download_illumina_paired_end.py` (compat launcher, listed in `pyproject.toml`) | kept |
| Duplicated functionality | legacy ENA/NCBI read engine vs. adapters: the adapter *wraps* the engine (no second implementation). Duplicate-grouping now has one rule set (`dedup.bucket_keys`) used by the in-memory and the SQL implementation (tested for identical results) | - |
| Inappropriate dependencies | declared but never imported: `aiohttp`, `pysradb`, `fastparquet`, `tqdm`, `pyarrow`; `biopython`, `numpy` used only by the legacy modules | **Removed** from `requirements.txt` / `pyproject.toml` (pandas, requests, pyyaml, country-converter, pycountry-convert, pycountry, openpyxl remain). A clean virtualenv with only these runs all tests |
| Scalability | whole result set held in a Python list and rewritten at the end; ENA reconcile in memory | **Fixed for the `genomes` command**: SQLite `RecordStore`, streamed outputs, persisted download state (see VALIDATION). The legacy `search` command and the ENA reconcile step inside `reads` still hold one search's rows in memory: bounded by repository size (ENA/NCBI per-organism sets), not yet by a disk-backed reconcile |
| Defects found by validation | see CHANGELOG 0.3.0: ENA date query with partial dates (HTTP 500), non-INSDC country spellings (Vietnam, Russia, ...) missing from the ENA country filter, NCBI efetch by run accession (HTTP 400), 10-hex duplicate-group ids colliding at 500k groups | fixed, each with a test |
| Hard-coded pathogens / paths / countries | none in adapters or workflow; remaining only in the legacy modules above | - |
| Security | no `shell=True` / `eval` / `verify=False`; API keys from environment only and redacted from logs, URLs and reports | tested |
| CI | workflow could not be written to `.github/` by the tooling used here | `github-ci.yml.txt` provided; copy to `.github/workflows/ci.yml` (see CONTRIBUTING). The test suite was run from a checkout directory with a different name to make sure CI does not depend on the folder being called `pipeline` |
| Backups | all `*.before_*_20261218` files kept | keep until you accept this validation |

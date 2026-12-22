# Release preparation and first real run

## 1. First real run (verified on 2026-12-19; see docs/VALIDATION.md for what was and was not tested)
Always search first, download second. A metadata-only run downloads nothing and writes the full report.

```bash
cd ~/NovaseqX_Plus/Black/pipeline
# a) bounded, single country: quick check that everything works on your machine (about a minute)
python pipeline.py genomes --organism "Acinetobacter baumannii" --country Egypt --data-type raw_reads \
  --repository all --library-strategy WGS --max-results 10 --metadata-only \
  --output-dir ~/NovaseqX_Plus/Black/pipeline_output/ab_test
# b) the continent, metadata only (country groups are queried separately; can take a long time: NCBI splits by date)
python pipeline.py genomes --organism "Acinetobacter baumannii" --continent Africa --data-type raw_reads \
  --repository all --library-strategy WGS --ena-country-prefilter true --metadata-only \
  --output-dir ~/NovaseqX_Plus/Black/pipeline_output/ab_africa
# c) read reports/ (retrieval summary: completeness statement, reconciliation, per-repository status), then download:
#    the same command without --metadata-only, with --yes
```
* Checksum verification on resume is the default (`--verify-on-resume size` makes restarts faster but blind to same-size corruption).
* **Long ENA queries.** A *bounded* search (`--max-results`) over a continent sends one ENA request containing every country (about 3.8 KB of URL for Africa). In the development sandbox the egress proxy refused such requests (HTTP 403 with the proxy's own "request blocked" text, starting between 30 and 40 countries, i.e. about 2.1-2.7 KB); ENA itself was not shown to reject them, and this was not tried on a real workstation. The pipeline reports it as `ena: failed` (exit code 1), never as an empty result. If you see it, use the unbounded form (b), which splits the countries into groups of `--country-chunk-size`, with `--metadata-only` first. See docs/VALIDATION.md section 5e.
* Read the `completeness` statement in the summary: it says when a repository was unreachable (DDBJ), when reconciliation is incomplete, and that a bounded retrieval is a sample, not a census.

## 2. Before the first commit
```bash
bash scripts/prepare_release.sh            # plan only; --apply performs the (reversible) moves it lists
git init && git add -A
python scripts/release_check.py --staged --list proposed_git_files.txt   # read-only; must print RELEASE CHECK PASSED
git status --short | less
```
`release_check.py` fails on FASTQ/FASTA/BAM/VCF/SQLite files, logs, caches, `.env`/keys/credential patterns, files over 5 MiB, the old Git history or `_local_archive`, and on missing README/LICENSE/docs/tests. It changes nothing.

## 3. Checklist that needs your workstation
| Item | Why | How |
|---|---|---|
| DDBJ search, pagination, accession lookup | host not reachable from the development sandbox | `docs/DDBJ_VALIDATION.md` |
| Expanded discovery on a real project | fixtures and live taxonomy only | `--expand-discovery` on a small project; read `expanded_discovery` in the summary |
| Nextflow, Docker, Apptainer | never executed | `docs/NEXTFLOW.md`, `containers/` |
| HTTP 429/403 | cannot be provoked on demand; fixtures only | watch `http` in the per-run results if it ever occurs |
| Decisions | `CITATION.cff` authors; whether `profiles/` stays or moves to `examples/profiles/` (touches tests, packaging and docs); old 680 GB `.git` archive should live outside the project (`prepare_release.sh` prints the command) | yours |

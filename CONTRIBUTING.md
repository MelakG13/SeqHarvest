# Contributing

1. Fork, create a branch, run `pip install -e '.[test]'` and `pytest` (offline tests run by default; `RUN_LIVE=1 pytest` also runs network tests).
2. **Adding a repository**: implement `RepositoryAdapter` (`modules/adapters/base.py`): `search()` yields `StandardRecord`s,
   `download()` fills file path/checksum/status, `remote_filter_support` declares which filters are `remote`, `local`, or
   `unsupported`. Register it in `registry.py`, add offline tests with mocked HTTP and one `RUN_LIVE` test.
3. No pathogen, country or region may be hard-coded in core logic; use configuration or data files (`modules/adapters/data/`).
4. Never commit FASTQ/FASTA data, databases, API keys or machine-specific paths (see `.gitignore`).
5. Respect repository terms: no authentication bypass, no download of restricted data.
6. Describe user-visible changes in `CHANGELOG.md`.

## Continuous integration
The workflow is stored as `github-ci.yml.txt` (the tool that prepared this repository could not write into `.github/`). Install it once, then review it:
```bash
mkdir -p .github/workflows && cp github-ci.yml.txt .github/workflows/ci.yml && git rm --cached github-ci.yml.txt 2>/dev/null; rm github-ci.yml.txt
```
It runs the offline tests on Python 3.10 and 3.12 and fails if data, databases or `.env` files are tracked. Live tests (`RUN_LIVE=1`) are not run in CI.

## License
`LICENSE` is MIT. MIT is permissive and common for research software and lets others reuse the code with attribution; if you want derivatives to stay open,
Apache-2.0 (explicit patent grant) or GPL-3.0 (copyleft) are the usual alternatives. Check any institutional or funder policy first. This is your decision: nothing has been published.

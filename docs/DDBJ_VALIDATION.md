# Validating the DDBJ adapter on a workstation

Status: **live-unverified.** `modules/ddbj_client.py` follows DDBJ Search's public documentation and is tested with fixtures only
(`tests/test_multirepo.py`). The development sandbox cannot reach `ddbj.nig.ac.jp`; a blocked host is reported as a **failed**
repository (`DdbjError: ProxyError ...`), never as an empty DDBJ dataset. The status changes to "verified" only after step 5 below passes
on a machine that can reach DDBJ, and the result is recorded in `docs/VALIDATION.md`.

## Procedure (about 10 minutes, no downloads)
1. **Reachability** (shows whether the host answers at all):
   `curl -sI https://ddbj.nig.ac.jp/search | head -1`
2. **Raw API shape** (run from the pipeline folder; prints the first entry exactly as DDBJ returns it, so you can compare it with the
   fields the parser expects: `identifier`, `organism`, `libraryStrategy`, `platform`, `dbXrefs`):
   `python - <<'EOF'`
   `from modules.ddbj_client import DdbjClient; import json`
   `c = DdbjClient(); print(json.dumps(c.http.get_json(c._url(c.opt["run_path"]), params={"taxonomyId": 470, "page": 1, "perPage": 2}), indent=1)[:3000])`
   `EOF`
3. **Built-in probe** (parses 3 runs and one BioSample with the client):
   `python validation/compare_repositories.py --probe-ddbj --taxid 470`
   Expected: `DDBJ probe OK`, run/BioSample/BioProject accessions, the service total, and BioSample country attributes.
4. If step 2 shows other field or parameter names, **change only the configuration** first (`adapters.ddbj` in your config:
   `base_url`, `run_path`, `taxid_param`, `page_param`, `page_size_param`, `biosample_path`); edit `normalize_run` only if names differ.
   Re-run step 3. Send me the (non-sensitive) step 2 output and I will adapt the parser and add it as a test fixture.
5. **Cross-check against another repository** with a small, known query (a DRR accession must also exist in ENA and NCBI SRA):
   `python pipeline.py genomes --organism "Acinetobacter baumannii" --data-type raw_reads --country Kenya --library-strategy WGS --repository ddbj,ena,ncbi_sra --metadata-only --output-dir ~/ddbj_check`
   `python validation/compare_repositories.py ~/ddbj_check`
   Pass criteria: DDBJ status `succeeded` (or `incomplete` with the 10,000-record explanation), DDBJ records > 0, a non-trivial overlap with ENA
   and NCBI_SRA (most DDBJ runs are INSDC mirrors), every DDBJ record has BioSample/BioProject accessions, and the country of the Kenya query
   matches (BioSample lookups succeeded: `missing_metadata.country` = 0).
6. **Download check** (one small DDBJ-origin `DRR` run): `python pipeline.py genomes ... --repository ddbj --max-results 1` without `--metadata-only`;
   the run must show `DOWNLOADED` only after FASTQ validation (SRA Toolkit route).

## Interpreting outcomes
| Outcome | Meaning |
|---|---|
| `failed` + `ProxyError` / `ConnectionError` / `HTTP 403` | DDBJ was not reachable; **no statement about DDBJ's content** |
| `failed` + "unrecognised DDBJ response shape" | The API differs from the parser; use step 4 |
| `incomplete` | The service's 10,000-records-per-query cap was reached; narrow the query (country, library strategy, taxon) |
| `no_records` | DDBJ answered successfully with zero matches (only trustworthy once the probe in step 3 has succeeded) |

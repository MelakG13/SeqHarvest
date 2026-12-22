# Validating the DDBJ adapter on a workstation

Status: **partly verified live (2026-12-22, workstation).** Verified by hand with `curl`/Python: the host is reachable; accession lookups
(`/entries/sra-run/<acc>`, `/entries/biosample/<acc>`, `/entries/sra-experiment/<acc>`) work; BioSample search by numeric `organism` and by
`geoLocName` works (taxid 470: 85,837 BioSamples; with `geoLocName=Egypt`: 460); `cursor` paging returns a second page. Found by the same probes:
the **run endpoint cannot be searched by taxon** (every `organism` value, including human, returns 0) and run entries carry no organism,
platform, country or date, so discovery was rebuilt on BioSample -> experiment -> runs. **Pipeline check (2026-12-22):** `--repository ddbj` for *A. baumannii*, Egypt, WGS, `--max-results 10` returned 10 complete records that all reconcile with ENA and NCBI_SRA. **Still not validated end to end:** an unbounded DDBJ search (paging beyond one page), `cursor` combined with filters (only
cursor+perPage is sent), deep paging beyond 10,000 BioSamples (flagged incomplete instead), and downloads of a DDBJ-origin run.
A blocked host is reported as a **failed** repository, never as an empty dataset. The status becomes "verified" only after step 5 passes.

## Procedure (about 10 minutes, no downloads)
1. **Reachability** (shows whether the host answers at all):
   `curl -sI https://ddbj.nig.ac.jp/search | head -1`
2. **Raw API shape** (run from the pipeline folder; prints the first BioSample exactly as DDBJ returns it, with its `dbXrefs` to experiments and runs):
   `python - <<'EOF'`
   `from modules.ddbj_client import DdbjClient; import json`
   `c = DdbjClient(); print(json.dumps(c.http.get_json(c._url(c.opt["search_path"]), params={"organism": 470, "geoLocName": "Egypt", "perPage": 1}), indent=1)[:3000])`
   `EOF`
3. **Built-in probe** (parses 3 runs and one BioSample with the client):
   `python validation/compare_repositories.py --probe-ddbj --taxid 470`
   Expected: `DDBJ probe OK`, run/BioSample/BioProject accessions, the service total, and BioSample country attributes.
4. If step 2 shows other field or parameter names, **change only the configuration** first (`adapters.ddbj` in your config:
   `base_url`, `search_path`, `experiment_path`, `organism_param`, `country_param`, `cursor_param`, `page_size_param`, `biosample_path`); edit the parsers only if field names differ.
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
| `failed` + "needs a numeric NCBI taxid" | The organism name could not be resolved to a taxid; DDBJ is not searched by name |
| note "BioSamples without a geographic location are not returned" | A country search is a server-side `geoLocName` match, so BioSamples with no location are never seen by DDBJ (ENA/NCBI cover them) |

# Validation results (2026-12-19)

Everything under "Tested" was executed and its output inspected; nothing is extrapolated. "Untested" lists what could not be run.
Environment: a cloud sandbox behind an HTTPS proxy (it blocks Entrez `usehistory=y`, URLs containing `offset=0`, and the Nextflow download host;
none of these is a repository fault, and the first one is what exercised the history-free NCBI path for real).

## Summary

| Area | State |
|---|---|
| Offline test suite | **396 passed, 1 skipped** (offline fixtures only; sections 5c and 5d say what was and was not checked live). Also passes in a clean virtualenv with only the declared dependencies and from a checkout folder not called `pipeline` |
| Genome retrieval: NCBI Datasets, NCBI Virus, Pathoplexus, BV-BRC | Tested live (demonstrations 1-5) |
| Raw-read discovery: ENA | Tested live |
| Raw-read discovery: NCBI SRA | Tested live **without** Entrez history (see below) |
| Raw-read download: ENA FASTQ | Tested live (md5 equal to ENA) |
| Raw-read download: NCBI SRA via SRA Toolkit 3.4.1 | Tested live on one run (read count equal to ENA) |
| Scale (1,000,000 records), restart, disk-space preflight | Tested (synthetic and mocked downloads) |
| **Nextflow workflow, `-resume`, Docker, Apptainer** | **UNTESTED** (could not be run here) |
| GISAID | Not implemented (credentials + Database Access Agreement) |

## 1. Demonstrations (re-run after all fixes; small, controlled)
Command: `MAX=5 ENA_BATCH=40 validation/run_demonstrations.sh`. Genomes: up to 5 records per repository, downloaded. Raw reads: bounded discovery of 30 runs (ENA), no download
(real read downloads are in section 2). After each run `validation/check_demo.py` re-checks every record against the request.
**Records outside the requested geography or time window: 0 in all ten outputs. FASTA length equal to the repository's length: 0 mismatches in all downloaded files.**

| # | Parameters | Genome repositories (records) | Genomes: unique accessions / samples, duplicate groups, downloaded | Reads (ENA): 30 runs | Errors / limits |
|---|---|---|---|---|---|
| 1 | *A. baumannii*, continent Africa, genome+assembly | BV-BRC 5, NCBI Datasets 5; NCBI Virus and Pathoplexus: no records (not viral) | 10 / 8, 2, **8** (2 skipped as duplicates) ; Egypt 5, Ghana 3, Morocco 1, Rwanda 1 | all 30 from Nigeria (the first candidates ENA returned; a bounded sample, not representative) | none |
| 2 | *K. pneumoniae*, Ethiopia | BV-BRC 5, NCBI Datasets 5 | 10 / 8, 2, **8** ; all Ethiopia | 30, all Ethiopia | none |
| 3 | *E. coli*, continent Europe, collection year 2022 | BV-BRC 5, NCBI Datasets 5 | 10 / 7, 2, **7**; all Switzerland | 30 (Germany 23, France 4, Denmark/Netherlands/Sweden 1 each), all 2022 | none |
| 4 | Measles, global | BV-BRC 5, NCBI Datasets 5, NCBI Virus 5, Pathoplexus 5 | 20 / 20, 1, **19** ; 13 records have no country in the source (shown as Unknown - global search keeps them) | 30 (Canada 17, USA 11, Uganda 1, unknown 1) | none |
| 5 | SARS-CoV-2, Japan / India / Thailand / Viet Nam, collection 2022 | BV-BRC 5, **NCBI Virus 5 via fallback** (`succeeded_with_fallback`), NCBI Datasets and Pathoplexus: no records | 10 / 10, 1, **10**; Thailand 6, India 4 | 30 (India 25, Japan 5), all 2022 | NCBI Virus fallback (section 3) |

Reading the numbers: in demos 1-3 the duplicate groups are GenBank/RefSeq assembly pairs (`assembly_pair`), which is why unique samples (8, 8, 7) are fewer than unique accessions (10); only the preferred copy of each pair is downloaded.
In demo 5 the group (3 records) was found by **identical sequence hash** (`sequence_exact`) between BV-BRC and NCBI Virus records, the first time that rule fired in a live run.
Bounded searches return what the repository supplies first; the 30 reads in demo 1 are all Nigerian although the Africa-wide set is larger (an exhaustive run is needed for a census).

Defects these demonstrations found and that are fixed (each has a regression test): (a) ENA date pre-filter with partial dates (`2022-01`) -> HTTP 500;
(b) a bounded search with a date window inspected only candidates outside the window and returned 0 runs; (c) ENA `country` terms lacked INSDC spellings (`Viet Nam`).
Demo 5 (reads) first returned `no_records`, then `failed` (HTTP 500), and only then the 30 runs, which is how (a)-(c) were found; the table is the final run of all five demonstrations.

## 2. NCBI SRA validation
| Check | Result |
|---|---|
| Entrez search, UID paging, history-free | `usehistory=y` refused (HTTP 403 in the sandbox). The fallback (UID lists, `[PDAT]` windows, `id=` batches by POST) delivered *A. baumannii* global, WGS: 12 experiments -> 19 unique runs, 12 records requested, 12 returned. Unit tests cover windows, token restore after restart, a day with more than 9,999 records (stops with an error instead of truncating) |
| Accession retrieval, pagination | as above; offsets advance by UIDs because one SRA UID can hold several runs |
| BioSample / BioProject relationships | present on every NCBI-sourced record tested (e.g. Ethiopia rows: SAMEA115121280 / PRJEB71962) |
| Metadata | NCBI-sourced and ENA-sourced rows agree on organism, country, collection date, BioSample, BioProject, strain, platform, instrument, layout, library fields for all 172 common runs (details in REPOSITORIES.md) |
| Geography on the NCBI side | BioSample `"Kenya"[geo_loc_name]` returns 51 BioSamples for *A. baumannii* at once (formerly the code scanned all 87,140). Kenya + Ethiopia, bounded 8: 8 Ethiopian runs, took ~7 min (SRA is one UID per request in this route: slow but correct) |
| FASTQ availability | **NCBI metadata carries no FASTQ link**; FASTQ is rebuilt by the SRA Toolkit. ENA carries links, sizes and md5 |
| SRA Toolkit download + conversion | `prefetch` + `fasterq-dump` 3.4.1 on `SRR26466682` (Kenya, *A. baumannii*): 5,164 reads, **same as ENA's published count**; second run did not download again |
| Retry / resume | mocked (partial files, Range requests, checksum mismatch, converter retries) + the live second-run reuse above. A transfer killed mid-way on a live server was not tested |
| ENA vs NCBI | same 172 accessions for Kenya + Ethiopia *A. baumannii* WGS; differences documented in REPOSITORIES.md. They are different catalogs and are not assumed identical |
| ENA real download | ERR4920417 (*K. pneumoniae*, Ethiopia): 2 FASTQ files, **md5 equal to ENA's**, 717,512 reads; re-run reused them in 14 s. (Earlier: ERR16915062, ERR12538513, also md5-equal) |

## 3. NCBI Virus HTTP 500 (SARS-CoV-2)
Diagnosed with direct requests: the unfiltered taxon query answers (8-12 s, 9.2 million records); `filter.geo_location`, `filter.host`, `filter.complete_only` return HTTP 500 after ~20 s, even for a one-day window;
date and RefSeq filters are fast. It is a deterministic server-side time budget, not a transient fault and not a bug in the adapter. The adapter retries once, falls back to the unfiltered query,
enforces geography/completeness locally and says so (`succeeded_with_fallback`). One repository failing never stops the others; the run ends with a status table
(`succeeded`, `succeeded_with_fallback`, `no_records`, `failed`, `failed_partial`, `not_applicable`); the exit code is 1 only if every repository failed, or any failed with `--strict`.
Cost of the fallback: it scans many more SARS-CoV-2 records than a filtered query would, so exhaustive runs of this taxon with geography are slow.

## 4. Geographic and taxonomic scope (offline, `tests/test_scope_validation.py`)
Global; Africa, Asia, Europe, North America, South America, Oceania (sizes and sample members); UN sub-regions (Eastern Africa, South-eastern Asia, unknown region raises); one country, several countries, duplicates;
alias normalization (USA, UK, Ivory Coast, Viet Nam, Lao PDR, Swaziland, Cape Verde, Russian Federation ...); species, genus, higher-rank taxIDs, several taxIDs; explicit missing-geography policy
(`geography.missing`), and which repositories cannot honour `include`. Live: demonstrations 1-5 covered continent, country, several countries, global, species and a taxID.
Note: canonical names are those of `country_converter` (e.g. `Vietnam`, not `Viet Nam`); ENA queries also send the INSDC spelling.
Not tested live: every UN region against every repository, genus- or family-level searches on every repository.

## 5. Large-scale retrieval
| Test | Result |
|---|---|
| 1,000,000 records into the store (`validation/scale_check.py 1000000`) | 14 s, peak 39 MB |
| Grouping 500,000 duplicate pairs (worst case: every record duplicated) | 42 s, peak 498 MB; decisions streamed to disk |
| Summary (SQL) and streamed TSV + CSV + JSONL output of 1,000,000 rows | 7 s and 45 s; database 332 MB |
| Restart | mocked adapter: first run leaves 3 FAILED, second run retries exactly those 3 plus one file deleted from disk (4 calls); `in_scope` keeps state across searches |
| Disk space | preflight compares the estimated bytes with free space and refuses to start (exit code 3) |
| Concurrency | genome downloads run in a thread pool (`download.threads`); the database is written from one thread |
| Exhaustive vs bounded | stated in the plan, the log and the summary; exhaustive never truncates silently (a repository that cannot finish is reported failed / failed_partial) |
NCBI-source geography discovery is slow: a bounded (10) *K. pneumoniae* Ethiopia run through `--read-source NCBI` had not finished after ~35 minutes and was stopped (the BioSample-first route resolves every matching BioSample before it can stop); use ENA for geography-bound read discovery, or accept the cost for NCBI. Not completed, so not claimed as validated.
Limits: the legacy read engine still reconciles one organism's ENA/NCBI rows in memory (hundreds of thousands of rows are fine; a disk-backed reconcile is future work); a real multi-million-record download was not run;
the 1M test is synthetic.

## 5b. Multi-repository raw reads: *A. baumannii*, WGS, all 58 African countries (2026-12-19)
Same query against each repository (country pre-filter on, exhaustive, 10 country groups). ENA and NCBI SRA were run separately and combined with the pipeline's own store/dedup/report code
(`validation/compare_repositories.py` recomputes the table from the metadata files). **DDBJ could not be searched: its host is blocked in the sandbox (reported `failed`).**

| Repository | Records | Unique runs | Unique samples | Only here | Also elsewhere | Direct FASTQ URL | SRA route only |
|---|---|---|---|---|---|---|---|
| ENA | 882 | 882 | 862 | 2 | 880 | 875 | 7 |
| NCBI_SRA | 967 | 967 | 947 | 87 | 880 | 0 | 967 |
| DDBJ | not retrieved (host blocked; the adapter is unverified live) | | | | | | |
| **Combined (deduplicated)** | | **969** | **949** | 89 in one repository | 880 in both | 875 | 94 |

* The overlap is 880 runs; ENA-only = 2 (ERR18377568, SRR37101843), NCBI-only = 87 (Niger 40, DR Congo 19, Egypt 13, South Africa 7, Nigeria 4, Tunisia 2, Morocco 1, Uganda 1).
* Checked directly on ENA for three NCBI-only runs (SRR41681934, SRR41681916, SRR33156107): **ENA does hold them, but with empty `country` and `scientific_name`**, so ENA's country/organism filtered search cannot see them while NCBI's BioSample `geo_loc_name` does. This is why one repository's complete paging is not global completeness: the single-repository (ENA-only) answer missed 87 runs (9%).
* NCBI without the BioSample country pre-filter (87,140 *A. baumannii* BioSamples to scan) was started and stopped after ~200 BioSamples in ~10 minutes: **not completed, not claimed**. The NCBI figures above use the pre-filter, which can miss BioSamples whose `geo_loc_name` is empty or spelled differently.
* NCBI SRA downloads use the SRA Toolkit; this was tested earlier on one run (SRR26466682) but **not on the 87 NCBI-only runs**. No download was repeated in this comparison (metadata only).
* The unknown-collection-date count in the report is 51 (ENA) / 55 (NCBI_SRA) because unusable text ("unknown", ...) counts as missing; no date filter was set, so these records are correctly kept (the earlier `missing_dates: exclude` line was only the default policy, now shown only with a date range).
* Unit tests cover the DDBJ parser with fixtures only (`tests/test_multirepo.py`); run `python validation/compare_repositories.py --probe-ddbj` on a machine that can reach ddbj.nig.ac.jp.

## 5c. Download repair, HTTP retries, reconciliation, expanded discovery (2026-12-19)
**"Not found by the other repository's search" is not "not in that repository".** Wording correction to 5b: the 87 runs called "NCBI-only" were *not matched by ENA's taxon/country-filtered search*;
85 of them exist in ENA (blank organism and country), 2 (SRR42332424, SRR42332428) were not in ENA on that day. Reconciliation by accession is what separates the two cases.

| Item | Fixture tests (offline, `tests/test_robust_download.py`, `tests/test_reconciliation.py`) | Live check (real repositories, this sandbox) |
|---|---|---|
| Corrupted / truncated file repair | flipped byte, truncation, invalid FASTQ, repeated failure, never overwriting an earlier `.invalid`, resume via `download_all` | **Done**: SRR28901339 (ENA, paired): one byte flipped in file 1, file 2 truncated; the re-run quarantined both, re-downloaded and both md5 equal ENA's published md5 |
| Interrupted download + resume | dropped connection mid-body resumed by Range; process killed, new manager resumes with `If-Range` | **Done earlier**: ERR10432785 (135 MB) killed, resumed at offset 1,048,576 (HTTP 206), md5 verified. The repair run above also survived two real `Connection reset` errors |
| HTTP 429 handling | `Retry-After` honoured, exponential backoff, retry limit | **Not done**: a 429 cannot be provoked on demand |
| HTTP 403 transient / permanent | `Retry-After`, rate-limit text, earlier-success evidence, permanent fail with one confirmation retry, 0 retries when configured | **Partly**: one transient ENA 403 was observed earlier (before this policy); it succeeded on the next run. The proxy's 403 for Entrez `usehistory=y` is a different layer (handled by the history-free fallback) |
| Accession reconciliation | found / not_found / could_not_check, unavailable repository, several runs of one BioSample, report groups | **Done**: ENA and NCBI lookups for SRR37101843, ERR18377568, SRR13438995, SRR00000001 (ENA found 3, NCBI found 2, the fourth is in neither; ERR18377568 is ENA-only; SRR37101843 is taxid 470 in ENA, 48296 in NCBI). End to end: ENA-only run (A. baumannii, WGS, Egypt, 25 runs): **25/25 located in NCBI_SRA by accession; DDBJ `could_not_check` for 25 (host blocked), not "absent"** |
| DDBJ run lookup | fake client only | **Not done** (host blocked in the sandbox) |
| Expanded discovery | classification rules, missing/conflicting metadata, provenance, no overwrite, no download of unconfirmed records | **Not done** against live repositories |

Bug found while testing: a flipped byte inside a gzip stream raised `zlib.error`, which the FASTQ validator did not treat as a validation failure (fixed, tested).

## 5d. Second review: taxonomy, caps, reconciliation efficiency, checksum default (2026-12-19)
Legend: **REAL** = executed against live ENA / NCBI from the development sandbox; **SIMULATED** = scripted fixtures (`tests/`), no network.

| Item | SIMULATED (fixtures) | REAL (live) |
|---|---|---|
| Taxonomy hierarchy | descendant / ancestor / unrelated / unresolved / service down, cache reuse, expansion workflow | **REAL**: NCBI Taxonomy efetch: 1310613 (A. baumannii strain) = descendant of 470; 48296 = *A. pittii* = unrelated; 469 (genus) = ancestor; 562 = unrelated; name "Acinetobacter baumannii" resolves to 470. The earlier SRR37101843 case (taxid 470 in ENA, 48296 in its NCBI BioSample) is therefore a real organism disagreement between repositories |
| Expansion caps | counts, cap+1 detection, per-sample attribution, unknown totals, exhaustive true/false | not run live at scale |
| Reconciliation cache / chunks / failure | second run sends 0 lookups, `not_found` expiry, `could_not_check` re-asked, failed chunk keeps earlier results, stop after N failed chunks, pacing + Retry-After on the real `_get` with a scripted session | **REAL**: ENA-only run (A. baumannii, WGS, Egypt, 25 runs) twice on one output folder: run 1 sent 50 lookups (25 NCBI_SRA, 25 DDBJ); run 2 sent 25 (DDBJ, `could_not_check`: host blocked) and served 25 NCBI_SRA answers from cache; both runs report `RECONCILIATION INCOMPLETE` because of DDBJ |
| Checksum vs size on resume | same-size corruption missed in `size` mode and caught by default; files with no md5 never reported verified | **REAL**: SRR28901339: one byte flipped in file 1 (size unchanged). `size` mode left it corrupt and said so; the default (`checksum`) found the mismatch, quarantined it as `.invalid`, re-downloaded; md5 equals ENA's |
| ENA direct FASTQ | - | **REAL**: SRR28901339 paired, md5 equal to ENA's published md5 |
| SRA Toolkit conversion | - | **REAL**: SRR41681935 via prefetch + fasterq-dump (single FASTQ, 57.6 MB); no repository md5 exists, the md5 is computed locally |
| Cross-repository fallback | preferred copy fails, other repository tried | **REAL**: ENA URL of SRR13438995 deliberately broken (404): recovered through NCBI_SRA. SRR21621384: a genuine ENA connection reset, recovered through NCBI_SRA |
| Interrupted download | killed process, Range resume | **REAL**: ERR10432785 (2 files, 67 + 69 MB): process killed mid-file; re-run kept the finished file, resumed the partial one from byte offset 32,505,856 and both md5 equal ENA's |
| HTTP 429 / 403 | **SIMULATED only** | **NOT validated live**: neither can be provoked on demand. Nothing in this table claims it |
| DDBJ | **SIMULATED only** | **NOT validated**: ddbj.nig.ac.jp is blocked in the sandbox (HTTP 403 from the proxy), reported as `could_not_check`, never as absent |

## 5e. ENA HTTP 403 on a continent-wide bounded search (2026-12-20)
Question: is the 403 seen for `--continent Africa --max-results 10` a software defect? **Real requests** from the development sandbox to the ENA portal, same query shape as the pipeline's, varying only the number of countries (each country is two terms, exact and prefix):

| countries in the query | request URL length | result |
|---|---|---|
| 1, 6, 12, 20, 30 | 226 - 2,093 chars | HTTP 200 |
| 40, 58 | 2,709 / 3,849 chars | **HTTP 403**, body `request blocked: "www.ebi.ac.uk" accepts only the requests that plugin ... list` |

The 403 body is the sandbox egress proxy's own policy text (no ENA headers or error), and the threshold is a URL length. Single-country (200), grouped-country (`--ena-country-prefilter true`: 10 groups of up to 6 countries, 882 unique runs, no errors) and continent-wide unbounded searches all work; only the bounded form puts every country in one request. Conclusion: **an environment limit, not a confirmed software defect**, so no code was changed. Not established: whether the real ENA service accepts a ~3.8 KB URL from a workstation (likely, unverified). Reporting was checked: the failed search is recorded as `repository_status.ena.status = failed` with the error text and the run exits 1; it is not shown as an empty success. If a workstation run shows the same refusal, the fix would be to send bounded multi-country queries in country groups (or by POST); that is a proposal, not implemented.

## 5f. DDBJ search against the live API (2026-12-22, workstation)
Real, by hand from the workstation (not the sandbox, which cannot reach DDBJ): the pipeline's first DDBJ search failed with HTTP 422 (`taxonomyId` unknown). Probes showed: run endpoint filters (`organism`, `geoLocName`, `libraryStrategy`) return 0 for every value (human 9606 and *E. coli* 562 included); a run entry has null organism/platform/country/date; BioSample search by numeric `organism=470` gives 85,837 hits (460 with `geoLocName=Egypt`) and lists linked experiments and runs; an experiment entry holds library strategy and platform; `cursor` paging works. The client was rebuilt accordingly (CHANGELOG 2026-12-22) with real responses as fixtures (`tests/fixtures/ddbj/`).
| Item | Status |
|---|---|
| DDBJ accession lookups (reconciliation) | **REAL**: Egypt test run, 4/4 found; their metadata was blank before this fix |
| DDBJ search with the rebuilt BioSample -> experiment -> run client | **REAL (small)**: workstation, 2026-12-22, `--repository ddbj --country Egypt --library-strategy WGS --max-results 10 --metadata-only`: 10 records, 10 unique runs, 0 dropped, 0 missing country/date/platform/strategy/BioSample/BioProject; all 10 were located in ENA and in NCBI_SRA by accession (reconciliation complete, 0 could-not-check). 194 of the BioSamples inspected had no linked run (assembly-only), stated in the notes. **Not validated:** a full unbounded country/continent search, cursor paging past the first page in practice, the 10,000 cap |
| DDBJ FASTQ download | **NOT validated** |

## 5g. First real download from the workstation (2026-12-23)
`--accession ERR10430241 --accession ERR10430244 --accession ERR10430282` (A. baumannii, Algeria, WGS, ENA direct FASTQ, paired): all three `DOWNLOADED`, each file validated after download (FASTQ read counts 1,221,994 / 1,550,632 / 1,511,088, byte counts as received; 810 MB in total, about 1-2.5 MB/s per file with 16 download threads allowed). **Two real transient failures were recovered:** `Connection refused` from ftp.sra.ebi.ac.uk (retried after 1 s, succeeded) and an **HTTP 403** from ENA (retried once as "403 without transient evidence", succeeded). This is the first live 403 observed; it is evidence that the retry rule works for an intermittent 403, not a test of persistent 403 or 429 handling (still fixtures only). **Independently verified by the user with `md5sum`: all six files (ERR10430241, ERR10430244, ERR10430282, `_1` and `_2`) equal the md5 values ENA's portal API publishes (`fastq_md5`).** Not validated: DDBJ/SRA-Toolkit-route download in this run, a full-scale download.

## 5h. Full download: *A. baumannii* WGS raw reads, 54 African states (2026-12-23 to 26, workstation)
**Real run, not simulated.** `--repository ena,ddbj --library-strategy WGS --exclude-accession SRR37101843`, 949 unique runs (930 BioSamples). Started with 16 download threads (about 15:04 on 12-23), resumed after a crash with 12 threads. Finished with exit status 0.

**Result (read from `runs.sqlite` and the disk by read-only scripts):** all 949 runs `downloaded`, 0 failed, 0 missing or empty files. 637 runs came through ENA (1,222 files), 312 through the **SRA Toolkit route** (`prefetch` + `fasterq-dump` + `pigz`; 589 files). Library layout from ENA's portal (`library_layout`) against files per run: 0 mismatches (585 + 277 paired runs with 2 files, 52 + 35 single-end runs with 1 file).

**What is verified**
- ENA files: every file was compared with ENA's published `fastq_md5` at download time and a second time afterwards from the recorded checksums: 1,222 of 1,222 equal, 0 differ. At the 12-24 morning audit, 24 distinct files had failed the md5 check after assembly (the broken-stream and offset-resume path); they were set aside as `*.part-invalid` (kept, never deleted) and all 24 had a replacement (21 through ENA with a passing md5, 3 through the SRA route). The evening inventory counted about 27 quarantined files; the extra ones were not examined individually.
- Every file passed the pipeline's FASTQ structure and read-count validation.

**What is NOT verified**
- The ENA files were not re-read after download (the recorded md5 is the one computed when the download finished). A full re-hash with `md5sum -c` is still to do.
- The 312 SRA-route runs (about a third) can only be validated structurally: the converted FASTQ is not byte-comparable to ENA's. Do not describe them as checksum-verified.
- Persistent 403 and 429 handling, Nextflow, Docker and Apptainer were not exercised.

**Faults found and fixed during this run**
- The first ENA-only run **aborted with `sqlite3.OperationalError: database is locked`** under 16 threads (11 runs had already been marked failed with the same error). The per-run status database used the default journal mode; it now uses WAL, and a database error while recording a failure no longer ends the run (two tests; CHANGELOG 2026-12-24). The lock itself was not reproduced; the cause is the most likely one from the code, not a proven one.
- **ENA cuts streams every few minutes and sometimes refuses connections** at 16 and at 12 threads (hundreds of `Connection refused` / `IncompleteRead` lines). Resume from the saved offset worked, but the retry budget counts progress-making attempts as failures, so many runs ran out of attempts and fell back to the SRA route (204 runs after the first 8 hours, 312 at the end). This is a known weakness; a progress-aware retry limit is proposed, not implemented.
- The machine was not idle: the output sat on a RAID5 array running degraded (3 of 4 disks) and a Kraken2 job was reading the same array, so throughput was low (15 MB/s for the pipeline at one point). Speeds in this section say nothing about the pipeline itself.

**Leftovers.** 92 valid-looking `.fastq.gz` files (20.7 GB) from abandoned routes remain next to the final files and are not listed in the database (84 ENA copies for runs that finished through the SRA route, 8 the other way). Use the metadata TSV or `runs.sqlite`, not a folder glob, to list final files.

## 6. Nextflow and containers: UNTESTED
See [NEXTFLOW.md](NEXTFLOW.md). Not executed: `main.nf`, `nextflow.config` (standard profile, resources, process execution, input validation, `-resume`, output publication),
Docker image, Apptainer image. Tested only: `merge_dedup.py` and the CLI commands the processes call.

## 7. Still to do on your machine
`bash cleanup_review.sh --legacy-modules` (dry run, then `--apply`); the Nextflow/container commands in NEXTFLOW.md; full-scale searches (all of Africa, all pathogens); `--retry-failed` for the 6 failed Africa runs;
a killed-mid-transfer resume on a real download; review of the licence choice (CONTRIBUTING.md); nothing has been published or committed to Git.

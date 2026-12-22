# Installation

Requirements: Python ≥ 3.10 (tested: 3.11 and 3.13, clean virtual environment, `pip install .`), outbound HTTPS to the repositories you use (NCBI, ENA, Pathoplexus, BV-BRC).

```bash
git clone <repo-url> && cd <repo>
python -m venv .venv && source .venv/bin/activate
pip install .                 # installs the `seqharvest` command (alias: `universal-wgs`); or: pip install -r requirements.txt
python -m pytest -q           # offline test-suite
```

Optional:
* **SRA Toolkit** (`prefetch`, `fasterq-dump`; v3.4.1 tested) - needed for `--read-source NCBI` downloads and as a fallback when ENA does not serve a run's FASTQ. Discovery works without it.
* `pigz` - faster FASTQ compression after SRA conversion.
* Environment: `NCBI_EMAIL`, `NCBI_API_KEY` (higher NCBI rate limit). Keys are read from the environment, never written to output.

Behind a restrictive proxy (some refuse long URLs: see docs/RELEASE.md), reduce `search.ena_lookup_batch_size` (default 200) and set `HTTPS_PROXY`/`REQUESTS_CA_BUNDLE`.
Containers: [NEXTFLOW.md](NEXTFLOW.md).

## Where output goes
Downloads, reports, databases, caches and logs are never written inside the repository. The default output root is,
in order: `$PIPELINE_OUTPUT_DIR`; a folder named `pipeline_output` next to your checkout
(`~/work/pipeline` writes to `~/work/pipeline_output`); or `~/pathogen_retrieval_output` for a pip-installed copy.
`--output-dir PATH` chooses a specific directory (relative paths are relative to where you run the command). A relative
`output.base_dir` in a config or profile is placed under the root. A directory inside the checkout is refused with an
explanation. Containers: mount a volume at `/output` (Docker) or set `PIPELINE_OUTPUT_DIR` (Apptainer defaults to
`~/pathogen_retrieval_output`). Nextflow keeps its published results and its work directory under the same root
(`--outdir`, `--workdir` override).

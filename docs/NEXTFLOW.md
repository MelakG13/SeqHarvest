# Nextflow and containers

**Assessment.** Nextflow is optional orchestration, not a replacement. The Python modules stay the single implementation
and remain usable alone (`python pipeline.py genomes ...`). Nextflow helps when you want per-repository parallel
discovery, sharded downloads over a cluster (SLURM), `-resume`, and Docker/Apptainer reproducibility. For a laptop
or one-off run, the plain CLI is simpler.

`nextflow/main.nf`: `DISCOVER` (one task per repository, metadata only) → `MERGE_DEDUP_REPORT` (`nextflow/merge_dedup.py`,
the same dedup module; nothing deleted) → optional `SHARD` → `DOWNLOAD` (preferred records only) with retries (3) and
failures surfaced, never ignored.

```bash
nextflow run nextflow/main.nf --organism "Escherichia coli" --continents Europe --data_types genome --max_results 50
nextflow run nextflow/main.nf ... --download true -profile apptainer   # also -profile docker | slurm
docker build -f containers/Dockerfile -t pathogen-retrieval:0.2.0 .
apptainer build pathogen-retrieval.sif containers/pathogen-retrieval.def
```

**Status (2026-12-19): NOT validated.** Attempted again in the development sandbox: Java 21 is present, but the Nextflow launcher needs
`www.nextflow.io`, which the sandbox network policy refuses, and there is no Docker daemon or Apptainer. So **`main.nf`, `nextflow.config`
(standard profile, resource settings, `-resume`, output publication), `containers/Dockerfile` and `containers/pathogen-retrieval.def` have never been run.**
What *is* tested: `nextflow/merge_dedup.py` (merge, dedup, shard round-trip; unit tests) and the Python command each process calls (`pipeline.py genomes ...`,
including `--accession`, `--metadata-only` and the restart behaviour). The Python dependency set the container installs was checked in a clean virtualenv.

Run these on your machine before relying on the workflow:
```bash
nextflow run nextflow/main.nf --organism "Escherichia coli" --continents Europe --data_types genome --max_results 5 -profile standard
nextflow run nextflow/main.nf ... -resume                      # second run must re-use cached tasks
docker build -f containers/Dockerfile -t pathogen-retrieval:0.2.0 . && docker run --rm pathogen-retrieval:0.2.0 python pipeline.py genomes --help
apptainer build pathogen-retrieval.sif containers/pathogen-retrieval.def
```
Treat the Nextflow wrapper and the containers as a reviewed draft until those commands succeed.

## Resource limits
Generate a machine-matched configuration and run Nextflow with it:
```bash
python pipeline.py resources --format nextflow > resources.config      # add --max-cpus / --max-memory to cap it
nextflow run nextflow/main.nf -c resources.config -profile docker ...
```
`nextflow/nextflow.config` also picks up `./resources.config` automatically. The `PIPELINE_*` variables written into the
file are passed into Docker and Apptainer by the profiles. See [RESOURCES.md](RESOURCES.md). Untested here: Nextflow, Docker and Apptainer were not available in the development sandbox.

## Output location
Results are published to `<output root>/nextflow` and the work directory is `<output root>/nextflow_work`, where the
output root is `$PIPELINE_OUTPUT_DIR` or the `pipeline_output` folder next to the checkout. Override with `--outdir` and `--workdir`.
For Docker: `docker run -v /path/on/host:/output pathogen-retrieval:0.2.0 genomes ...`.

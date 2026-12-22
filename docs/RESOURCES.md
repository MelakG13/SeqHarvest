# Resource-aware execution

The pipeline detects the machine it runs on and chooses how much to use. Nothing is hard-coded per
machine size; the numbers below are what the same rules produce for simulated systems
(`python pipeline.py resources --simulate CPUS:GB`).

## What is detected (`modules/resources.py`)
CPUs (affinity, cgroup v1/v2 quota, SLURM/SGE/PBS allocation), RAM (`/proc/meminfo`, then sysconf/sysctl; cgroup and
SLURM memory limits), free disk in the output and temp directories, OS/architecture, environment (native, Docker,
Podman, Apptainer/Singularity, Kubernetes, SLURM job) and which of docker, apptainer, nextflow, java,
prefetch, fasterq-dump and pigz are on `PATH`. Any probe that fails is reported and replaced by a conservative
fallback (1 CPU, 4 GB); detection never aborts a run.

## Policy
- Reserve 15% of CPUs (at least 1 core) and max(2 GB, 15%) of RAM for the system. Never allocate everything.
- Threads per SRA conversion = min(8, max(1, usable CPUs / 4)); memory per conversion = max(2 GB, (1 + threads) GB).
- Concurrent conversions = min(usable CPUs / threads, usable RAM / memory per conversion, 32), further reduced by free scratch space.
- Download threads = min(16, 2 x usable CPUs, 50% of RAM / 256 MB). The cap of 16 is politeness to the repositories, not a hardware limit.
- API calls are sequential per repository. Rates stay at NCBI 3/s (10/s with an API key) and ENA 2/s; higher requests produce a warning.
- Disk preflight before any download: final size (known sizes, plus an assumption for unknown ones, `download.assumed_run_gb`)
  and SRA scratch (about 3-4x the `.sra` size per concurrent conversion). Not enough space means exit code 3 before anything is fetched.
- Deduplication memory is estimated (about 1 KB per record) and a warning is printed when it would exceed half the budget.

## Overrides
| Flag | Environment variable | `config.yaml` key |
|---|---|---|
| `--max-cpus N` | `PIPELINE_MAX_CPUS` | `resources.max_cpus` |
| `--max-memory 32GB` | `PIPELINE_MAX_MEMORY` | `resources.max_memory` |
| `--max-processes N` | `PIPELINE_MAX_PROCESSES` | `resources.max_processes` |
| `--download-threads N` (alias `--threads`) | `PIPELINE_DOWNLOAD_THREADS` | `resources.download_threads` / `download.threads` |
| `--threads-per-process N` (alias `--conversion-threads`) | `PIPELINE_THREADS_PER_PROCESS` | `resources.threads_per_process` / `download.conversion_threads` |

Precedence: command line, then environment, then config file, then automatic. A request above the detected hardware
is capped (CPUs, RAM) or warned about (processes, threads), and every run prints which source decided each value.
An explicit `download.threads` or `download.conversion_threads` number in an existing config still works.

## Example allocations (simulated, default settings)
| System (CPUs / RAM) | Budget (CPUs / RAM) | Concurrent conversions | Threads each | RAM each | Download threads |
|---|---|---|---|---|---|
| 4 / 8 GB | 3 / 6.0 GB | 3 | 1 | 2 GB | 6 |
| 8 / 16 GB | 7 / 13.4 GB | 6 | 1 | 2 GB | 14 |
| 16 / 32 GB | 14 / 27.2 GB | 4 | 3 | 4 GB | 16 |
| 24 / 64 GB | 20 / 54.4 GB | 4 | 5 | 6 GB | 16 |
| 64 / 128 GB | 54 / 108.8 GB | 6 | 8 | 9 GB | 16 |
| 128 / 256 GB | 109 / 217.6 GB | 13 | 8 | 9 GB | 16 |
## Python, Nextflow and containers use the same numbers
- Python: `genomes` and the legacy commands call `resources.resolve()` at start-up, print the allocation, and apply it
  (`fasterq-dump --threads/--mem`, a process semaphore, download pool size).
- Nextflow: `python pipeline.py resources --format nextflow > resources.config` writes executor limits and per-process
  `cpus`, `memory`, `maxForks` and `PIPELINE_*` variables. `nextflow/nextflow.config` includes `./resources.config` when it exists.
- Docker: `python pipeline.py resources --format docker` prints `--cpus --memory -e PIPELINE_*` for `docker run`. Inside a
  container the cgroup limits are detected automatically, so the Python side adapts even without those variables.
- Apptainer/Singularity: pass the `PIPELINE_*` variables (the Nextflow profile whitelists them); SLURM allocations are read from `SLURM_*`.

## Reporting
`retrieval_summary.json` contains `resources.allocation` (what was decided and why) and `resources.actual_usage`
(wall time, CPU seconds, peak RSS, disk growth).

## Not verified
The allocation rules, overrides, detection fallbacks, preflight and semaphore are covered by `tests/test_resources.py`
on simulated systems. The generated Nextflow config and Docker options were only checked as text; Nextflow, Docker and
Apptainer were not run in the development sandbox.

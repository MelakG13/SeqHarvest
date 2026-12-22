"""Resource detection and allocation: one place that decides how much of the machine the pipeline may use.

Everything is computed from what the machine reports; there are no per-machine profiles. Precedence for every
setting (highest first): command-line flag > environment variable (``PIPELINE_*``) > ``resources:`` section of the
YAML configuration > automatic. The result is written into the settings the pipeline already uses
(``download.threads``, ``download.conversion_threads``, ``search.*_requests_per_second``), so there is a single
resource-management system and the same numbers reach the Python code, Nextflow (``resources.config``) and Docker
(``--cpus`` / ``--memory``).

Detection never fails: every probe is optional and falls back to a conservative value, and the plan says which
probes were unavailable.
"""

from __future__ import annotations

import argparse
import math
import os
import platform
import re
import resource as _resource
import shutil
import subprocess
import threading
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Iterable

GB = 1024 ** 3
MB = 1024 ** 2

# ---- policy constants (fractions and caps, not machine profiles) -------------------------------------------------
CPU_RESERVE_FRACTION = 0.15      # always leave at least this share of the cores to the OS and other programs
MIN_CPU_RESERVE = 1
MEM_RESERVE_FRACTION = 0.15      # ... and this share of RAM, with a floor
MIN_MEM_RESERVE = 2 * GB
MIN_USABLE_MEM = 1 * GB
MAX_THREADS_PER_PROCESS = 8      # fasterq-dump / pigz stop scaling well beyond this
MAX_DOWNLOAD_THREADS = 16        # courtesy limit towards ENA / NCBI mirrors, whatever the hardware
MAX_PROCESSES = 32
MEM_PER_DOWNLOAD_STREAM = 256 * MB
SRA_TMP_FACTOR = 3.0             # fasterq-dump needs roughly 3x the .sra size as scratch space (plus the .sra itself)
DEFAULT_ASSUMED_RUN_BYTES = 2 * GB
NCBI_RATE_NO_KEY, NCBI_RATE_WITH_KEY, ENA_RATE_PUBLISHED = 3.0, 10.0, 50.0
DEDUP_BYTES_PER_RECORD = 1000    # measured worst case: 500,000 duplicate pairs (1,000,000 rows) peaked at ~0.5 GB

ENV_VARS = {
    "max_cpus": "PIPELINE_MAX_CPUS", "max_memory": "PIPELINE_MAX_MEMORY", "max_processes": "PIPELINE_MAX_PROCESSES",
    "download_threads": "PIPELINE_DOWNLOAD_THREADS", "threads_per_process": "PIPELINE_THREADS_PER_PROCESS",
}


# =====================================================================================================================
# parsing
# =====================================================================================================================
_MEM_RE = re.compile(r"^\s*([0-9]*\.?[0-9]+)\s*([kmgtp]?)i?b?\s*$", re.IGNORECASE)
_MEM_UNITS = {"": 1, "k": 1024, "m": MB, "g": GB, "t": 1024 * GB, "p": 1024 ** 5}


def parse_memory(value: Any) -> int:
    """'16GB', '16 G', '512m', 8589934592 -> bytes. Plain numbers are bytes. Raises ValueError otherwise."""
    if isinstance(value, bool):
        raise ValueError(f"invalid memory size: {value!r}")
    if isinstance(value, (int, float)):
        if value <= 0:
            raise ValueError(f"memory must be positive: {value!r}")
        return int(value)
    m = _MEM_RE.match(str(value))
    if not m:
        raise ValueError(f"invalid memory size: {value!r} (examples: 16GB, 512MB)")
    size = int(float(m.group(1)) * _MEM_UNITS[m.group(2).lower()])
    if size <= 0:
        raise ValueError(f"memory must be positive: {value!r}")
    return size


def format_bytes(n: float) -> str:
    n = float(n)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if abs(n) < 1024 or unit == "TB":
            return f"{n:.0f} {unit}" if unit == "B" else f"{n:.1f} {unit}"
        n /= 1024
    return f"{n:.1f} TB"


def nextflow_memory(n_bytes: int) -> str:
    """Nextflow memory literal; rounds down so a limit is never exceeded."""
    return f"{max(1, int(n_bytes // GB))} GB"


# =====================================================================================================================
# detection
# =====================================================================================================================
@dataclass
class SystemResources:
    cpus: int                              # logical CPUs this process may run on (affinity, cgroup quota and scheduler limits applied)
    cpus_physical_hint: int | None         # os.cpu_count() before limits, for the report
    memory_total: int                      # bytes the process may use (cgroup limit applied)
    memory_available: int | None           # bytes currently free for new allocations, if known
    os_name: str
    machine: str
    environment: str                       # native | docker | podman | kubernetes | apptainer | singularity | slurm-job
    disk_free: dict[str, int] = field(default_factory=dict)       # path -> free bytes
    tools: dict[str, str | None] = field(default_factory=dict)    # tool -> path or None
    limits: list[str] = field(default_factory=list)               # where each limit came from (cgroup, affinity, SLURM, ...)
    unavailable: list[str] = field(default_factory=list)          # probes that failed (degraded gracefully)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _read_text(path: str) -> str | None:
    try:
        return Path(path).read_text().strip()
    except (OSError, UnicodeDecodeError):
        return None


def _cgroup_cpu_limit() -> float | None:
    v2 = _read_text("/sys/fs/cgroup/cpu.max")
    if v2:
        quota, _, period = v2.partition(" ")
        if quota != "max" and quota.isdigit() and period.isdigit() and int(period) > 0:
            return int(quota) / int(period)
        return None
    quota, period = _read_text("/sys/fs/cgroup/cpu/cpu.cfs_quota_us"), _read_text("/sys/fs/cgroup/cpu/cpu.cfs_period_us")
    if quota and period and quota.lstrip("-").isdigit() and int(quota) > 0 and int(period) > 0:
        return int(quota) / int(period)
    return None


def _cgroup_memory_limit() -> int | None:
    for path in ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"):
        v = _read_text(path)
        if v and v.isdigit() and int(v) < 1 << 60:       # "max" or a huge number means unlimited
            return int(v)
    return None


def _cgroup_memory_used() -> int | None:
    for path in ("/sys/fs/cgroup/memory.current", "/sys/fs/cgroup/memory/memory.usage_in_bytes"):
        v = _read_text(path)
        if v and v.isdigit():
            return int(v)
    return None


def _meminfo() -> tuple[int | None, int | None]:
    """(total, available) from /proc/meminfo; falls back to sysconf, then to sysctl (macOS/BSD)."""
    text = _read_text("/proc/meminfo")
    if text:
        vals = {}
        for line in text.splitlines():
            key, _, rest = line.partition(":")
            parts = rest.split()
            if parts and parts[0].isdigit():
                vals[key] = int(parts[0]) * 1024
        total = vals.get("MemTotal")
        avail = vals.get("MemAvailable") or (vals.get("MemFree", 0) + vals.get("Cached", 0) or None)
        if total:
            return total, avail
    try:
        total = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
        try:
            return total, os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_AVPHYS_PAGES")
        except (ValueError, OSError):
            return total, None
    except (ValueError, OSError, AttributeError):
        pass
    try:
        out = subprocess.run(["sysctl", "-n", "hw.memsize"], capture_output=True, text=True, timeout=5).stdout.strip()
        if out.isdigit():
            return int(out), None
    except (OSError, subprocess.SubprocessError):
        pass
    return None, None


def _environment() -> str:
    if os.environ.get("APPTAINER_CONTAINER") or os.environ.get("APPTAINER_NAME"):
        return "apptainer"
    if os.environ.get("SINGULARITY_CONTAINER") or os.environ.get("SINGULARITY_NAME"):
        return "singularity"
    if os.environ.get("KUBERNETES_SERVICE_HOST"):
        return "kubernetes"
    if Path("/.dockerenv").exists():
        return "docker"
    cg = _read_text("/proc/1/cgroup") or ""
    if "docker" in cg or "containerd" in cg:
        return "docker"
    if "libpod" in cg or os.environ.get("container") == "podman":
        return "podman"
    if os.environ.get("SLURM_JOB_ID"):
        return "slurm-job"
    return "native"


def _slurm_cpus() -> int | None:
    for var in ("SLURM_CPUS_PER_TASK", "SLURM_CPUS_ON_NODE", "NSLOTS", "PBS_NP"):      # SLURM, SGE, PBS
        v = os.environ.get(var)
        if v and v.isdigit() and int(v) > 0:
            return int(v)
    return None


def _slurm_memory() -> int | None:
    per_node = os.environ.get("SLURM_MEM_PER_NODE")                       # megabytes
    if per_node and per_node.isdigit():
        return int(per_node) * MB
    per_cpu, cpus = os.environ.get("SLURM_MEM_PER_CPU"), _slurm_cpus()
    if per_cpu and per_cpu.isdigit() and cpus:
        return int(per_cpu) * MB * cpus
    return None


def detect(paths: Iterable[str | os.PathLike] = ()) -> SystemResources:
    """Detect the resources this process may use. Never raises."""
    limits: list[str] = []
    unavailable: list[str] = []

    logical = os.cpu_count()
    if not logical:
        unavailable.append("cpu_count")
    cpus = logical or 1
    try:
        affinity = len(os.sched_getaffinity(0))
        if affinity < cpus:
            cpus = affinity
            limits.append(f"cpu affinity: {affinity}")
    except (AttributeError, OSError):
        unavailable.append("sched_getaffinity")
    quota = _cgroup_cpu_limit()
    if quota is not None and quota < cpus:
        cpus = max(1, int(math.floor(quota + 0.5)))
        limits.append(f"cgroup cpu quota: {quota:.2f}")
    sl = _slurm_cpus()
    if sl is not None and sl < cpus:
        cpus = sl
        limits.append(f"scheduler allocation: {sl} cpus")

    total, avail = _meminfo()
    if total is None:
        unavailable.append("memory")
        total = 4 * GB                                     # conservative guess when nothing can be read
        limits.append("memory unknown: assuming 4 GB")
    cg = _cgroup_memory_limit()
    if cg is not None and cg < total:
        total = cg
        used = _cgroup_memory_used()
        avail = max(0, cg - used) if used is not None else None
        limits.append(f"cgroup memory limit: {format_bytes(cg)}")
    slm = _slurm_memory()
    if slm is not None and slm < total:
        total = slm
        avail = None
        limits.append(f"scheduler allocation: {format_bytes(slm)}")
    if avail is not None:
        avail = min(avail, total)

    free: dict[str, int] = {}
    for p in dict.fromkeys(str(x) for x in paths if x):
        probe = Path(p)
        while not probe.exists() and probe != probe.parent:
            probe = probe.parent                           # not created yet: measure the nearest existing parent
        try:
            free[str(p)] = shutil.disk_usage(probe).free
        except OSError:
            unavailable.append(f"disk_usage:{p}")

    tools = {name: shutil.which(name) for name in
             ("docker", "podman", "apptainer", "singularity", "nextflow", "java", "prefetch", "fasterq-dump", "pigz")}
    return SystemResources(cpus=cpus, cpus_physical_hint=logical, memory_total=int(total),
                           memory_available=None if avail is None else int(avail), os_name=platform.system() or "unknown",
                           machine=platform.machine() or "unknown", environment=_environment(), disk_free=free,
                           tools=tools, limits=limits, unavailable=unavailable)


def simulated(cpus: int, memory_gb: float, *, available_gb: float | None = None, environment: str = "native",
              disk_free_gb: float = 500.0, paths: Iterable[str] = ("out", "tmp")) -> SystemResources:
    """A machine that does not exist, for tests and for documenting behaviour on other hardware."""
    return SystemResources(cpus=cpus, cpus_physical_hint=cpus, memory_total=int(memory_gb * GB),
                           memory_available=int((available_gb if available_gb is not None else memory_gb * 0.9) * GB),
                           os_name="Linux", machine="x86_64", environment=environment,
                           disk_free={p: int(disk_free_gb * GB) for p in paths}, tools={}, limits=["simulated"])


# =====================================================================================================================
# planning
# =====================================================================================================================
@dataclass
class Overrides:
    max_cpus: int | None = None
    max_memory: int | None = None            # bytes
    max_processes: int | None = None
    download_threads: int | None = None
    threads_per_process: int | None = None
    sources: dict[str, str] = field(default_factory=dict)    # setting -> cli | env | config

    @classmethod
    def collect(cls, config: dict[str, Any] | None = None, args: argparse.Namespace | None = None,
                env: dict[str, str] | None = None) -> "Overrides":
        env = os.environ if env is None else env
        cfg = (config or {}).get("resources") or {}
        out = cls()
        for name in ENV_VARS:
            cli = getattr(args, name, None) if args else (config or {}).get("resources_cli", {}).get(name)
            for source, value in (("cli", cli),
                                  ("env", env.get(ENV_VARS[name])), ("config", cfg.get(name))):
                if value in (None, "", "auto"):
                    continue
                try:
                    parsed = parse_memory(value) if name == "max_memory" else int(value)
                except ValueError as exc:
                    raise ValueError(f"{name} ({source}): {exc}") from None
                if parsed < 1:
                    raise ValueError(f"{name} ({source}) must be at least 1")
                setattr(out, name, parsed)
                out.sources[name] = source
                break
        return out


@dataclass
class ResourcePlan:
    cpus_detected: int
    cpus_usable: int                  # budget for the whole run
    memory_detected: int
    memory_usable: int                # budget for the whole run, bytes
    max_processes: int                # concurrent CPU-heavy tasks (SRA conversions, Nextflow forks)
    threads_per_process: int
    memory_per_process: int           # bytes
    download_threads: int             # concurrent file downloads (network-bound)
    api_requests_per_second: dict[str, float]
    api_concurrency_per_repository: int
    store_cache_bytes: int
    tmp_dir: str
    out_dir: str
    environment: str
    executor: str
    settings_source: dict[str, str]   # setting -> auto | cli | env | config
    warnings: list[str] = field(default_factory=list)
    detected: SystemResources | None = None

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d.pop("detected", None)
        d["system"] = self.detected.to_dict() if self.detected else None
        return d

    @property
    def memory_per_process_mb(self) -> int:
        return int(self.memory_per_process // MB)


def plan(system: SystemResources, overrides: Overrides | None = None, *, out_dir: str | os.PathLike = "results",
         tmp_dir: str | os.PathLike | None = None, has_ncbi_key: bool = False, requested: dict[str, Any] | None = None,
         config_download_threads: int | None = None) -> ResourcePlan:
    """Compute an allocation. `requested` carries user-requested values from the legacy settings (e.g. an explicit
    ``download.threads`` in YAML) only to produce warnings and to be honoured; it never changes the arithmetic."""
    ov = overrides or Overrides()
    warnings: list[str] = []
    src = {k: "auto" for k in ("max_cpus", "max_memory", "max_processes", "download_threads", "threads_per_process")}
    src.update(ov.sources)

    # --- CPU budget: detected minus a safety margin, then the user's cap ------------------------------------------
    reserve_c = max(MIN_CPU_RESERVE, int(round(system.cpus * CPU_RESERVE_FRACTION)))
    cpus_usable = max(1, system.cpus - reserve_c)
    if ov.max_cpus is not None:
        if ov.max_cpus > system.cpus:
            warnings.append(f"--max-cpus {ov.max_cpus} exceeds the {system.cpus} CPU(s) available; using {system.cpus}.")
        cpus_usable = max(1, min(ov.max_cpus, system.cpus))        # an explicit cap is taken literally (no extra margin)

    # --- memory budget -------------------------------------------------------------------------------------------
    reserve_m = max(MIN_MEM_RESERVE, int(system.memory_total * MEM_RESERVE_FRACTION))
    mem_usable = max(MIN_USABLE_MEM, system.memory_total - reserve_m)
    if system.memory_available is not None:
        mem_usable = max(MIN_USABLE_MEM, min(mem_usable, system.memory_available - 1 * GB))
    if system.memory_total < MIN_MEM_RESERVE + MIN_USABLE_MEM:
        warnings.append(f"Only {format_bytes(system.memory_total)} of memory: running with the minimum settings; "
                        "large searches may not fit (they are processed from disk, but grouping duplicates needs RAM).")
    if ov.max_memory is not None:
        if ov.max_memory > system.memory_total:
            warnings.append(f"--max-memory {format_bytes(ov.max_memory)} exceeds the {format_bytes(system.memory_total)} available; "
                            f"using {format_bytes(system.memory_total)}.")
        mem_usable = max(MIN_USABLE_MEM, min(ov.max_memory, system.memory_total))

    # --- per-process settings ---------------------------------------------------------------------------------------
    tpp = ov.threads_per_process or min(MAX_THREADS_PER_PROCESS, max(1, cpus_usable // 4))
    if ov.threads_per_process and ov.threads_per_process > cpus_usable:
        warnings.append(f"threads-per-process {ov.threads_per_process} exceeds the usable CPUs ({cpus_usable}); the process would oversubscribe the CPU.")
    mem_pp = max(2 * GB, (1 + tpp) * GB)
    by_cpu = max(1, cpus_usable // tpp)
    by_mem = max(1, mem_usable // mem_pp)
    procs = min(by_cpu, by_mem, MAX_PROCESSES)
    if ov.max_processes is not None:
        procs = ov.max_processes
        if ov.max_processes > min(by_cpu, by_mem):
            warnings.append(f"--max-processes {ov.max_processes} x {tpp} thread(s) x {format_bytes(mem_pp)} would use up to "
                            f"{ov.max_processes * tpp} CPU(s) / {format_bytes(ov.max_processes * mem_pp)}; the budget is "
                            f"{cpus_usable} CPU(s) / {format_bytes(mem_usable)}. Risk of oversubscription.")
    if ov.threads_per_process and ov.max_processes is None:
        procs = max(1, min(procs, cpus_usable // tpp))

    # --- downloads: network bound, so limited by memory per stream and by repository politeness ---------------
    dl = ov.download_threads
    if dl is None:
        dl = min(MAX_DOWNLOAD_THREADS, max(2, cpus_usable * 2), max(1, int(mem_usable * 0.5 // MEM_PER_DOWNLOAD_STREAM)))
        if config_download_threads and src.get("download_threads") == "auto":
            dl = config_download_threads                                  # legacy explicit YAML value stays honoured
            src["download_threads"] = "config"
    if dl > MAX_DOWNLOAD_THREADS:
        warnings.append(f"{dl} concurrent downloads is above the {MAX_DOWNLOAD_THREADS} that ENA/NCBI mirrors tolerate politely; "
                        "expect throttling or blocking.")
    if dl * MEM_PER_DOWNLOAD_STREAM > mem_usable:
        warnings.append(f"{dl} download threads need about {format_bytes(dl * MEM_PER_DOWNLOAD_STREAM)} of buffers; "
                        f"budget is {format_bytes(mem_usable)}.")

    rates = {"NCBI": NCBI_RATE_WITH_KEY if has_ncbi_key else NCBI_RATE_NO_KEY, "ENA": 2.0}
    store_cache = int(min(512 * MB, max(16 * MB, mem_usable * 0.05)))

    tmp = str(tmp_dir or Path(out_dir) / "tmp")
    return ResourcePlan(
        cpus_detected=system.cpus, cpus_usable=cpus_usable, memory_detected=system.memory_total, memory_usable=int(mem_usable),
        max_processes=int(procs), threads_per_process=int(tpp), memory_per_process=int(mem_pp), download_threads=int(dl),
        api_requests_per_second=rates, api_concurrency_per_repository=1, store_cache_bytes=store_cache, tmp_dir=tmp,
        out_dir=str(out_dir), environment=system.environment,
        executor=_executor(system), settings_source=src, warnings=warnings + _system_warnings(system), detected=system)


def _executor(system: SystemResources) -> str:
    return "slurm" if system.environment == "slurm-job" else "local"


def _system_warnings(system: SystemResources) -> list[str]:
    out = []
    if system.unavailable:
        out.append("Could not detect: " + ", ".join(system.unavailable) + " (conservative defaults used).")
    return out


# =====================================================================================================================
# applying the plan to the existing settings
# =====================================================================================================================
def _unset(value: Any) -> bool:
    return value is None or (isinstance(value, str) and value.strip().lower() in ("", "auto"))


def resolve(config: dict[str, Any], args: argparse.Namespace | None = None, *, out_dir: str | os.PathLike | None = None,
            system: SystemResources | None = None, env: dict[str, str] | None = None) -> ResourcePlan:
    """Detect, plan and write the result into `config` (download.threads, download.conversion_threads, search rates, ...).
    Settings the user already set explicitly (CLI, environment, config) are never overwritten."""
    out_dir = out_dir or (config.get("output", {}) or {}).get("base_dir") or "results"
    download = config.setdefault("download", {})
    search = config.setdefault("search", {})
    tmp_dir = download.get("temp_dir") or str(Path(out_dir) / "tmp")
    system = system or detect([out_dir, tmp_dir])
    overrides = Overrides.collect(config, args, env)

    legacy_threads = None if _unset(download.get("threads")) else int(download["threads"])
    if legacy_threads is not None and overrides.download_threads is None:
        overrides.download_threads, overrides.sources["download_threads"] = legacy_threads, "config"
    legacy_conv = None if _unset(download.get("conversion_threads")) else int(download["conversion_threads"])
    if legacy_conv is not None and overrides.threads_per_process is None:
        overrides.threads_per_process, overrides.sources["threads_per_process"] = legacy_conv, "config"

    p = plan(system, overrides, out_dir=out_dir, tmp_dir=tmp_dir,
             has_ncbi_key=bool((config.get("ncbi", {}) or {}).get("api_key")))

    download["threads"] = p.download_threads
    download["conversion_threads"] = p.threads_per_process
    download["max_processes"] = p.max_processes
    download["memory_per_process_mb"] = p.memory_per_process_mb
    if _unset(search.get("ncbi_requests_per_second")):
        search["ncbi_requests_per_second"] = None                 # None = the client's own 3/s (10/s with key) policy
    elif float(search["ncbi_requests_per_second"]) > p.api_requests_per_second["NCBI"]:
        p.warnings.append(f"ncbi_requests_per_second={search['ncbi_requests_per_second']} exceeds NCBI's limit of "
                          f"{p.api_requests_per_second['NCBI']:g}/s ({'with' if p.api_requests_per_second['NCBI'] > 3 else 'without'} an API key).")
    if not _unset(search.get("ena_requests_per_second")) and float(search["ena_requests_per_second"]) > ENA_RATE_PUBLISHED:
        p.warnings.append(f"ena_requests_per_second={search['ena_requests_per_second']} exceeds ENA's published limit of {ENA_RATE_PUBLISHED:g}/s.")
    global LAST_PLAN
    LAST_PLAN = p
    set_process_limit(p.max_processes)
    return p


LAST_PLAN: "ResourcePlan | None" = None


# =====================================================================================================================
# a global limit for CPU-heavy subprocesses (SRA conversion), so downloads can be many but conversions are bounded
# =====================================================================================================================
_slots: threading.BoundedSemaphore | None = None
_slots_n = 0


def set_process_limit(n: int) -> None:
    global _slots, _slots_n
    _slots_n = max(1, int(n))
    _slots = threading.BoundedSemaphore(_slots_n)


class process_slot:
    """`with process_slot():` blocks until one of the allowed CPU-heavy tasks may start."""

    def __enter__(self):
        if _slots is not None:
            _slots.acquire()
        return self

    def __exit__(self, *exc):
        if _slots is not None:
            _slots.release()


# =====================================================================================================================
# disk
# =====================================================================================================================
@dataclass
class DiskCheck:
    ok: bool
    messages: list[str]
    final_bytes: int
    tmp_bytes: int


def sra_tmp_bytes(largest_run_bytes: int, concurrent: int) -> int:
    """Scratch space for `concurrent` simultaneous conversions of runs of at most `largest_run_bytes`."""
    return int(concurrent * largest_run_bytes * (1 + SRA_TMP_FACTOR))


def disk_preflight(final_bytes: int, tmp_bytes: int, out_dir: str | os.PathLike, tmp_dir: str | os.PathLike | None = None,
                   reserve_gb: float = 1.0) -> DiskCheck:
    """Compare what a download needs with what is free; output and scratch may share a filesystem."""
    reserve = int(reserve_gb * GB)
    out_free = detect([out_dir]).disk_free.get(str(out_dir))
    tmp_free = detect([tmp_dir]).disk_free.get(str(tmp_dir)) if tmp_dir else None
    msgs: list[str] = []
    ok = True
    same_fs = tmp_dir is None or _same_device(out_dir, tmp_dir)
    if out_free is None:
        msgs.append(f"Could not measure free space in {out_dir}; continuing without a disk check.")
    elif same_fs:
        need = final_bytes + tmp_bytes + reserve
        if need > out_free:
            ok = False
            msgs.append(f"Not enough disk space in {out_dir}: need ~{format_bytes(need)} (final {format_bytes(final_bytes)} + scratch "
                        f"{format_bytes(tmp_bytes)} + reserve {format_bytes(reserve)}), {format_bytes(out_free)} free.")
    else:
        if final_bytes + reserve > out_free:
            ok = False
            msgs.append(f"Not enough disk space in {out_dir}: need ~{format_bytes(final_bytes + reserve)}, {format_bytes(out_free)} free.")
        if tmp_free is not None and tmp_bytes + reserve > tmp_free:
            ok = False
            msgs.append(f"Not enough scratch space in {tmp_dir}: need ~{format_bytes(tmp_bytes + reserve)}, {format_bytes(tmp_free)} free.")
    return DiskCheck(ok, msgs, final_bytes, tmp_bytes)


def _same_device(a: str | os.PathLike, b: str | os.PathLike) -> bool:
    def nearest(p):
        p = Path(p)
        while not p.exists() and p != p.parent:
            p = p.parent
        return p
    try:
        return os.stat(nearest(a)).st_dev == os.stat(nearest(b)).st_dev
    except OSError:
        return True


def conversions_that_fit(free_tmp_bytes: int, largest_run_bytes: int, wanted: int, reserve_bytes: int = GB) -> int:
    """How many simultaneous conversions the scratch space can hold (at least one); never more than wanted."""
    per = max(1, int(largest_run_bytes * (1 + SRA_TMP_FACTOR)))
    return max(1, min(wanted, int(max(0, free_tmp_bytes - reserve_bytes) // per)))


def estimate_dedup_memory(n_records: int) -> int:
    return int(n_records * DEDUP_BYTES_PER_RECORD)


# =====================================================================================================================
# reporting
# =====================================================================================================================
def summary_lines(p: ResourcePlan) -> list[str]:
    s = p.detected
    src = lambda k: "" if p.settings_source.get(k, "auto") == "auto" else f"  [{p.settings_source[k]}]"
    lines = ["Resources:",
             f"  system        : {s.os_name} {s.machine}, {s.environment}, {s.cpus} CPU(s), {format_bytes(s.memory_total)} RAM"
             + (f" ({format_bytes(s.memory_available)} free)" if s.memory_available is not None else "") if s else "  system        : unknown",
             f"  budget        : {p.cpus_usable} of {p.cpus_detected} CPU(s){src('max_cpus')}, {format_bytes(p.memory_usable)} of {format_bytes(p.memory_detected)} RAM{src('max_memory')} (rest left to the system)",
             f"  conversions   : {p.max_processes} at a time{src('max_processes')} x {p.threads_per_process} thread(s){src('threads_per_process')} x {format_bytes(p.memory_per_process)}",
             f"  downloads     : {p.download_threads} concurrent{src('download_threads')}",
             f"  API           : sequential per repository; NCBI {p.api_requests_per_second['NCBI']:g}/s, ENA {p.api_requests_per_second['ENA']:g}/s",
             f"  scratch / out : {p.tmp_dir} / {p.out_dir}"]
    if s:
        for path, free in s.disk_free.items():
            lines.append(f"  disk free     : {format_bytes(free)} in {path}")
        if s.limits:
            lines.append("  limits seen   : " + "; ".join(s.limits))
    lines += [f"  WARNING: {w}" for w in p.warnings]
    return lines


def to_nextflow_config(p: ResourcePlan) -> str:
    """`resources.config` for Nextflow: same numbers as the Python side. Include with `-c resources.config`."""
    return f"""// generated by `python pipeline.py resources --format nextflow` ({time.strftime('%Y-%m-%d')}); do not edit - regenerate
// based on {p.cpus_detected} CPU(s) / {format_bytes(p.memory_detected)} detected, {p.cpus_usable} CPU(s) / {format_bytes(p.memory_usable)} budgeted
executor {{
    name = '{p.executor}'
    cpus = {p.cpus_usable}
    memory = '{nextflow_memory(p.memory_usable)}'
}}
params {{
    max_cpus = {p.cpus_usable}
    max_memory = '{nextflow_memory(p.memory_usable)}'
    download_threads = {p.download_threads}
    threads_per_process = {p.threads_per_process}
    max_processes = {p.max_processes}
}}
process {{
    withName: DISCOVER          {{ cpus = 1; memory = '{nextflow_memory(max(2 * GB, p.memory_per_process))}'; maxForks = {max(1, min(p.max_processes, 8))} }}
    withName: MERGE_DEDUP_REPORT {{ cpus = 1; memory = '{nextflow_memory(min(p.memory_usable, max(4 * GB, p.memory_per_process)))}' }}
    withName: SHARD             {{ cpus = 1; memory = '2 GB' }}
    withName: DOWNLOAD          {{ cpus = {p.threads_per_process}; memory = '{nextflow_memory(p.memory_per_process)}'; maxForks = {p.max_processes}
                                  env.PIPELINE_MAX_CPUS = '{p.threads_per_process}'
                                  env.PIPELINE_MAX_MEMORY = '{nextflow_memory(p.memory_per_process)}'
                                  env.PIPELINE_DOWNLOAD_THREADS = '{max(1, p.download_threads // p.max_processes)}'
                                  env.PIPELINE_MAX_PROCESSES = '1' }}
}}
docker {{ runOptions = '-u $(id -u):$(id -g) --cpus {p.threads_per_process} --memory {max(1, p.memory_per_process // GB)}g' }}
"""


def docker_run_options(p: ResourcePlan) -> str:
    return (f"--cpus {p.cpus_usable} --memory {max(1, p.memory_usable // GB)}g "
            f"-e PIPELINE_MAX_CPUS={p.cpus_usable} -e PIPELINE_MAX_MEMORY={max(1, p.memory_usable // GB)}GB")


def apptainer_options(p: ResourcePlan) -> str:
    return (f"--env PIPELINE_MAX_CPUS={p.cpus_usable} --env PIPELINE_MAX_MEMORY={max(1, p.memory_usable // GB)}GB "
            "(Apptainer has no cgroup flags unless the site enables them; the pipeline honours these variables)")


# =====================================================================================================================
# actual usage
# =====================================================================================================================
class UsageMonitor:
    """Measures what a run actually used: wall time, CPU seconds, peak memory (this process and its children), disk growth."""

    def __init__(self, out_dir: str | os.PathLike | None = None):
        self.out_dir = Path(out_dir) if out_dir else None
        self._t0 = time.monotonic()
        self._r0 = (_resource.getrusage(_resource.RUSAGE_SELF), _resource.getrusage(_resource.RUSAGE_CHILDREN))
        self._free0 = self._free()

    def _free(self) -> int | None:
        if not self.out_dir:
            return None
        return detect([self.out_dir]).disk_free.get(str(self.out_dir))

    def report(self) -> dict[str, Any]:
        s, c = _resource.getrusage(_resource.RUSAGE_SELF), _resource.getrusage(_resource.RUSAGE_CHILDREN)
        scale = 1 if platform.system() == "Darwin" else 1024                         # ru_maxrss: bytes on macOS, KB on Linux
        cpu = (s.ru_utime + s.ru_stime - self._r0[0].ru_utime - self._r0[0].ru_stime
               + c.ru_utime + c.ru_stime - self._r0[1].ru_utime - self._r0[1].ru_stime)
        free1 = self._free()
        return {"wall_seconds": round(time.monotonic() - self._t0, 1), "cpu_seconds": round(cpu, 1),
                "peak_rss_bytes": int(max(s.ru_maxrss, c.ru_maxrss) * scale), "peak_rss": format_bytes(max(s.ru_maxrss, c.ru_maxrss) * scale),
                "disk_used_bytes": None if self._free0 is None or free1 is None else max(0, self._free0 - free1)}


# =====================================================================================================================
# command line
# =====================================================================================================================
def add_arguments(parser: argparse.ArgumentParser) -> None:
    g = parser.add_argument_group("resources (default: detected automatically, with a safety margin left to the system)")
    g.add_argument("--max-cpus", type=int, help="Upper limit of CPUs the run may use.")
    g.add_argument("--max-memory", help="Upper limit of RAM, e.g. 16GB or 512MB.")
    g.add_argument("--max-processes", type=int, help="Concurrent CPU-heavy tasks (SRA conversions, Nextflow forks).")
    g.add_argument("--download-threads", type=int, help="Concurrent file downloads (same setting as download.threads).")
    g.add_argument("--threads-per-process", type=int, help="Threads for each conversion process (download.conversion_threads).")


def apply_aliases(args: argparse.Namespace) -> None:
    """The long-standing --threads / --conversion-threads flags are the same settings as the new names."""
    if getattr(args, "download_threads", None) is None and getattr(args, "threads", None):
        args.download_threads = args.threads
    if getattr(args, "threads_per_process", None) is None and getattr(args, "conversion_threads", None):
        args.threads_per_process = args.conversion_threads


def main(argv: list[str] | None = None) -> int:
    """`python pipeline.py resources`: show what was detected and what would be used. Writes nothing unless asked."""
    import json
    import sys
    import yaml
    p = argparse.ArgumentParser(prog="pipeline.py resources", description=main.__doc__)
    p.add_argument("--config")
    p.add_argument("--output-dir")
    p.add_argument("--format", choices=["text", "json", "nextflow", "docker"], default="text")
    p.add_argument("--simulate", metavar="CPUS:GB", help="Plan for a machine with this many CPUs and GB of RAM, e.g. 16:32 (documentation / testing).")
    add_arguments(p)
    args = p.parse_args(argv)
    cfg: dict[str, Any] = {}
    if args.config:
        with open(args.config, encoding="utf-8") as fh:
            cfg = yaml.safe_load(fh) or {}
    out = args.output_dir or (cfg.get("output", {}) or {}).get("base_dir") or "results"
    system = None
    if args.simulate:
        cpus, _, gb = args.simulate.partition(":")
        system = simulated(int(cpus), float(gb), paths=[out, str(Path(out) / "tmp")])
    try:
        plan_ = resolve(cfg, args, out_dir=out, system=system)
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if args.format == "json":
        print(json.dumps(plan_.to_dict(), indent=2, default=str))
    elif args.format == "nextflow":
        print(to_nextflow_config(plan_))
    elif args.format == "docker":
        print(docker_run_options(plan_))
    else:
        print("\n".join(summary_lines(plan_)))
    return 0

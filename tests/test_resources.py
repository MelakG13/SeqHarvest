"""Resource manager: parsing, detection fallbacks, allocation on simulated systems, overrides, preflight, integration."""
import argparse

import pytest

from modules import resources as R
from modules.resources import GB, Overrides, plan, simulated

SYSTEMS = [(4, 8), (8, 16), (16, 32), (24, 64), (64, 128), (128, 256)]


def p_for(cpus, gb, **ov):
    return plan(simulated(cpus, gb), Overrides(**ov))


@pytest.mark.parametrize("cpus,gb", SYSTEMS)
def test_allocation_never_oversubscribes_and_leaves_a_margin(cpus, gb):
    p = p_for(cpus, gb)
    assert 1 <= p.cpus_usable <= cpus - 1                              # at least one core left to the system
    assert p.memory_usable <= gb * GB * 0.85 + 1 and p.memory_usable >= GB   # 15% (or 2 GB) kept free
    assert p.max_processes * p.threads_per_process <= p.cpus_usable    # no CPU oversubscription
    assert p.max_processes * p.memory_per_process <= max(p.memory_usable, p.memory_per_process)
    assert 1 <= p.download_threads <= R.MAX_DOWNLOAD_THREADS
    assert p.threads_per_process <= R.MAX_THREADS_PER_PROCESS
    assert not [w for w in p.warnings if "oversubscription" in w]


def test_allocation_grows_with_the_machine():
    small, big = p_for(4, 8), p_for(64, 128)
    assert (small.cpus_usable, small.max_processes, small.download_threads) < (big.cpus_usable, big.max_processes, big.download_threads)
    assert p_for(128, 256).download_threads == p_for(64, 128).download_threads == R.MAX_DOWNLOAD_THREADS   # politeness cap, not hardware
    assert p_for(4, 8).max_processes == 3 and p_for(4, 8).threads_per_process == 1


def test_memory_can_be_the_binding_constraint():
    p = plan(simulated(64, 6, available_gb=3))                  # many cores, little RAM
    assert p.max_processes * p.memory_per_process <= p.memory_usable + p.memory_per_process
    assert p.max_processes < p.cpus_usable // p.threads_per_process


def test_overrides_are_literal_and_exceeding_hardware_warns():
    p = p_for(8, 16, max_cpus=2, max_memory=4 * GB, max_processes=1, download_threads=3, threads_per_process=2)
    assert (p.cpus_usable, p.memory_usable, p.max_processes, p.download_threads, p.threads_per_process) == (2, 4 * GB, 1, 3, 2)
    over = p_for(4, 8, max_cpus=64, max_memory=512 * GB)
    assert over.cpus_usable == 4 and over.memory_usable == 8 * GB
    assert any("--max-cpus" in w for w in over.warnings) and any("--max-memory" in w for w in over.warnings)
    heavy = p_for(8, 16, max_processes=20)
    assert any("oversubscription" in w for w in heavy.warnings)
    assert any("politely" in w for w in p_for(8, 16, download_threads=64).warnings)


@pytest.mark.parametrize("text,expected", [("16GB", 16 * GB), ("16 G", 16 * GB), ("512m", 512 * 1024 ** 2), (2048, 2048), ("1.5GB", int(1.5 * GB))])
def test_parse_memory(text, expected):
    assert R.parse_memory(text) == expected


@pytest.mark.parametrize("bad", ["lots", "-1GB", "0", "", True])
def test_parse_memory_rejects_nonsense(bad):
    with pytest.raises(ValueError):
        R.parse_memory(bad)


def test_precedence_cli_over_env_over_config_over_auto():
    cfg = {"resources": {"max_cpus": 6, "max_memory": "10GB"}}
    env = {"PIPELINE_MAX_CPUS": "5", "PIPELINE_MAX_MEMORY": "9GB", "PIPELINE_MAX_PROCESSES": "2"}
    args = argparse.Namespace(max_cpus=4, max_memory=None, max_processes=None, download_threads=None, threads_per_process=None)
    ov = Overrides.collect(cfg, args, env)
    assert (ov.max_cpus, ov.max_memory, ov.max_processes) == (4, 9 * GB, 2)
    assert ov.sources == {"max_cpus": "cli", "max_memory": "env", "max_processes": "env"}
    assert Overrides.collect({}, None, {}).max_cpus is None
    with pytest.raises(ValueError):
        Overrides.collect({"resources": {"max_cpus": 0}}, None, {})


def test_resolve_fills_existing_settings_but_never_overwrites_user_values():
    cfg = {"download": {"threads": 4, "conversion_threads": "auto"}, "output": {"base_dir": "/tmp/x"}}
    p = R.resolve(cfg, None, system=simulated(16, 32), env={})
    assert cfg["download"]["threads"] == 4 and p.settings_source["download_threads"] == "config"   # the user's YAML value wins
    assert cfg["download"]["conversion_threads"] == p.threads_per_process and cfg["download"]["max_processes"] == p.max_processes
    auto = {"download": {"threads": "auto"}}
    p2 = R.resolve(auto, None, system=simulated(16, 32), env={})
    assert auto["download"]["threads"] == p2.download_threads


def test_api_rate_limits_are_checked_not_scaled_with_hardware():
    p = R.resolve({"search": {"ncbi_requests_per_second": 30}}, None, system=simulated(64, 128), env={})
    assert any("exceeds NCBI" in w for w in p.warnings)
    assert R.resolve({"ncbi": {"api_key": "k"}}, None, system=simulated(4, 8), env={}).api_requests_per_second["NCBI"] == 10
    assert R.resolve({}, None, system=simulated(4, 8), env={}).api_requests_per_second["NCBI"] == 3


def test_detection_degrades_gracefully(monkeypatch, tmp_path):
    monkeypatch.setattr(R, "_meminfo", lambda: (None, None))
    monkeypatch.setattr(R.os, "cpu_count", lambda: None)
    monkeypatch.setattr(R.os, "sched_getaffinity", lambda pid: (_ for _ in ()).throw(OSError()), raising=False)
    s = R.detect([tmp_path / "not" / "created" / "yet"])
    assert s.cpus == 1 and s.memory_total == 4 * GB and {"cpu_count", "memory"} <= set(s.unavailable)
    assert list(s.disk_free.values())[0] > 0                    # nearest existing parent measured
    p = plan(s)
    assert p.max_processes >= 1 and any("Could not detect" in w for w in p.warnings)


def test_container_and_scheduler_limits_are_honoured(monkeypatch):
    monkeypatch.setattr(R, "_cgroup_cpu_limit", lambda: 2.0)
    monkeypatch.setattr(R, "_cgroup_memory_limit", lambda: 3 * GB)
    monkeypatch.setattr(R, "_cgroup_memory_used", lambda: 1 * GB)
    s = R.detect()
    assert s.cpus <= 2 and s.memory_total <= 3 * GB and s.memory_available <= 2 * GB
    assert any("cgroup" in x for x in s.limits)
    monkeypatch.setenv("SLURM_CPUS_PER_TASK", "1"); monkeypatch.setenv("SLURM_MEM_PER_NODE", "2048")
    s2 = R.detect()
    assert s2.cpus == 1 and s2.memory_total == 2 * GB


def test_disk_preflight_counts_scratch_and_reduces_conversions(tmp_path):
    ok = R.disk_preflight(1, 1, tmp_path, None, reserve_gb=0)
    assert ok.ok
    bad = R.disk_preflight(10 ** 18, 0, tmp_path, None)
    assert not bad.ok and "Not enough disk space" in bad.messages[0]
    assert R.sra_tmp_bytes(2 * GB, 3) == int(3 * 2 * GB * 4)
    assert R.conversions_that_fit(20 * GB, 2 * GB, wanted=8) == 2           # (20-1)/8 GB
    assert R.conversions_that_fit(0, 2 * GB, wanted=8) == 1                 # never below one


def test_process_slot_bounds_concurrency():
    import threading, time
    R.set_process_limit(2)
    live, peak, lock = 0, 0, threading.Lock()
    def work():
        nonlocal live, peak
        with R.process_slot():
            with lock:
                live += 1; peak = max(peak, live)
            time.sleep(0.05)
            with lock:
                live -= 1
    ts = [threading.Thread(target=work) for _ in range(8)]
    [t.start() for t in ts]; [t.join() for t in ts]
    assert peak == 2


def test_generated_nextflow_and_docker_settings_match_the_plan():
    p = plan(simulated(16, 32))
    nf = R.to_nextflow_config(p)
    assert f"cpus = {p.cpus_usable}" in nf and f"maxForks = {p.max_processes}" in nf and "--memory" in nf
    assert f"max_memory = '{p.memory_usable // GB} GB'" in nf
    assert f"--cpus {p.cpus_usable}" in R.docker_run_options(p) and "PIPELINE_MAX_MEMORY" in R.docker_run_options(p)


def test_usage_monitor_reports_actuals(tmp_path):
    m = R.UsageMonitor(tmp_path)
    sum(range(10 ** 6))
    r = m.report()
    assert r["wall_seconds"] >= 0 and r["peak_rss_bytes"] > 0 and r["cpu_seconds"] >= 0


def test_summary_text_mentions_every_decision():
    text = "\n".join(R.summary_lines(plan(simulated(8, 16))))
    for word in ("budget", "conversions", "downloads", "API", "scratch"):
        assert word in text


def test_cli_resources_command(capsys):
    assert R.main(["--simulate", "16:32", "--max-cpus", "4"]) == 0
    out = capsys.readouterr().out
    assert "4 of 16 CPU(s)" in out and "[cli]" in out
    assert R.main(["--max-memory", "banana"]) == 2


def test_workflow_cli_flags_reach_the_plan(monkeypatch, tmp_path):
    from modules.adapters import workflow
    args = workflow.build_parser().parse_args(["--organism", "X", "--threads", "3", "--conversion-threads", "2", "--max-cpus", "2", "--max-memory", "4GB", "--max-processes", "1"])
    cfg = workflow.load_config(args)
    p = R.resolve(cfg, None, system=simulated(32, 64), env={})
    assert (p.download_threads, p.threads_per_process, p.cpus_usable, p.memory_usable, p.max_processes) == (3, 2, 2, 4 * GB, 1)

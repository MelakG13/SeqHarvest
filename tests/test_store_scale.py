"""Large-scale behaviour: streaming store, SQL dedup parity, restart recovery, disk preflight, mode semantics."""
import json
import resource
import time

import pytest

from modules.adapters import dedup, registry, workflow
from modules.adapters.base import RepositoryAdapter, SearchQuery
from modules.adapters.schema import StandardRecord
from modules.adapters.store import RecordStore


def _rec(i, repo="ENA", **kw):
    return StandardRecord(repository=repo, accession=f"ERR{i:09d}", data_type="raw_reads", country="Kenya",
                          collection_date="2020-01-01", biosample_accession=f"SAMEA{i:09d}", file_size=1000, **kw)


def test_store_dedup_matches_in_memory_rules(tmp_path):
    recs = [StandardRecord(repository="ENA", accession="ERR1", data_type="raw_reads", sra_accession="ERR1"),
            StandardRecord(repository="NCBI", accession="ERR1", data_type="raw_reads", sra_accession="ERR1"),
            StandardRecord(repository="NCBI_Datasets", accession="GCA_1.1", data_type="genome", assembly_accession="GCA_000001.1"),
            StandardRecord(repository="NCBI_Datasets", accession="GCF_1.1", data_type="genome", assembly_accession="GCF_000001.1"),
            StandardRecord(repository="ENA", accession="ERR9", data_type="raw_reads", sra_accession="ERR9")]
    mem = [StandardRecord(**{**r.__dict__}) for r in recs]
    prio = ["NCBI_Datasets", "ENA", "NCBI"]
    dedup.group_duplicates(mem, repository_priority=prio)
    st = RecordStore(tmp_path / "s.sqlite")
    st.add_many(recs, "x")
    st.group_duplicates(prio)
    got = {(r.repository, r.accession): (bool(r.duplicate_group_id), r.preferred, r.duplicate_basis) for r in st.iter_records()}
    want = {(r.repository, r.accession): (bool(r.duplicate_group_id), r.preferred, r.duplicate_basis) for r in mem}
    assert got == want
    assert st.count("duplicate_group_id != ''") == 4


def test_scope_and_state_survive_a_new_search(tmp_path):
    st = RecordStore(tmp_path / "s.sqlite")
    st.add_many([_rec(1), _rec(2)], "ENA")
    st.update(1, download_status="DOWNLOADED", file_path="/x")
    st.begin_search()
    assert st.count() == 0                                    # old rows are out of scope, not deleted
    st.add_many([_rec(1)], "ENA")
    r = next(st.iter_records())
    assert (st.count(), r.download_status, r.file_path) == (1, "DOWNLOADED", "/x")   # resumed with state


def test_large_store_streams_with_flat_memory(tmp_path):
    n = 200_000
    st = RecordStore(tmp_path / "big.sqlite")
    before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    t = time.time()
    st.add_many((_rec(i) for i in range(n)), "ENA")           # generator: never materialised
    st.group_duplicates(["ENA"])
    seen = sum(1 for _ in st.iter_records())
    grew_mb = (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss - before) / 1024
    assert seen == n and st.count() == n
    assert grew_mb < 400, f"memory grew {grew_mb:.0f} MB for {n} records"
    print(f"{n} records in {time.time()-t:.1f}s, +{grew_mb:.0f} MB")


def _adapter(tmp_files, fail_first=True):
    calls = {"n": 0}

    class A(RepositoryAdapter):
        name = "fake"
        supported_data_types = ("raw_reads",)
        capabilities = {}
        def search(self, query):
            for i in range(25):
                yield _rec(i, "fake")
        def download(self, r, dest_dir):
            calls["n"] += 1
            if fail_first and r.accession.endswith("3") and calls["n"] <= 25:
                r.download_status = "FAILED_NETWORK"
                return r
            f = tmp_files / r.accession
            f.write_text("x")
            r.download_status, r.file_path = "DOWNLOADED", str(f)
            return r
    return A, calls


def test_interrupted_download_resumes_and_retries_failures(monkeypatch, tmp_path):
    A, calls = _adapter(tmp_path / "files")
    (tmp_path / "files").mkdir()
    monkeypatch.setattr(registry, "ADAPTERS", {"fake": A}); monkeypatch.setattr(workflow, "ADAPTERS", {"fake": A})
    monkeypatch.setattr(workflow, "get_adapter", lambda n, o, e: A(o, e))
    cfg = {"organism": {"taxids": [1]}, "data_types": ["raw_reads"], "repositories": ["fake"], "output": {"base_dir": str(tmp_path / "o")}}
    assert workflow.run(cfg, yes=True) == 1                   # some FAILED -> non-zero, listed
    assert "ERR000000003" in (tmp_path / "o/reports/failed_downloads.tsv").read_text()
    first = calls["n"]
    for f in (tmp_path / "files").glob("ERR000000007"): f.unlink()   # a file lost after the run
    assert workflow.run(cfg, yes=True) == 0                   # restart: only failed + missing are retried
    assert calls["n"] - first == 4                            # failed ERR..3, ..13, ..23 + the lost ERR..7 only


def test_dry_run_writes_nothing_and_modes_are_stated(monkeypatch, tmp_path, capsys):
    A, _ = _adapter(tmp_path)
    monkeypatch.setattr(registry, "ADAPTERS", {"fake": A}); monkeypatch.setattr(workflow, "ADAPTERS", {"fake": A})
    monkeypatch.setattr(workflow, "get_adapter", lambda n, o, e: A(o, e))
    base = {"organism": {"taxids": [1]}, "data_types": ["raw_reads"], "repositories": ["fake"], "output": {"base_dir": str(tmp_path / "o")}}
    assert workflow.run(base, dry_run=True) == 0
    assert not (tmp_path / "o").exists()                                   # nothing written
    assert '"mode": "exhaustive"' in capsys.readouterr().out
    assert workflow.run({**base, "search": {"max_results": 3}}, dry_run=True) == 0
    out = capsys.readouterr().out
    assert '"mode": "bounded"' in out and "BOUNDED" in out
    assert workflow.retrieval_mode(SearchQuery(max_results=5))["complete"] is False


def test_disk_space_preflight_refuses_before_downloading(monkeypatch, tmp_path):
    A, calls = _adapter(tmp_path)
    monkeypatch.setattr(registry, "ADAPTERS", {"fake": A}); monkeypatch.setattr(workflow, "ADAPTERS", {"fake": A})
    monkeypatch.setattr(workflow, "get_adapter", lambda n, o, e: A(o, e))
    monkeypatch.setattr(workflow.shutil, "disk_usage", lambda p: type("U", (), {"free": 10_000})())   # 25 runs x 1000 B + reserve > free
    cfg = {"organism": {"taxids": [1]}, "data_types": ["raw_reads"], "repositories": ["fake"],
           "download": {"min_free_gb": 0.00001}, "output": {"base_dir": str(tmp_path / "o")}}
    assert workflow.run(cfg, yes=True) == 3 and calls["n"] == 0

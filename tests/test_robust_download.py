"""Fixture-based regression tests for download repair and HTTP retry handling.

No test here contacts a live repository: ``requests.get`` is replaced by a
scripted fake.  Live behaviour is documented separately in docs/VALIDATION.md.
"""
from __future__ import annotations

import gzip
import hashlib
import json
from email.utils import formatdate

import pytest
import requests

from pipeline.modules.database import RunDatabase
from pipeline.modules import fastq_download as fd
from pipeline.modules.fastq_download import FastqDownloadManager
from pipeline.modules.http_retry import RetryPolicy, decide, parse_retry_after


def _gz(text: bytes = b"@r1\nACGT\n+\n!!!!\n@r2\nGGCC\n+\n####\n") -> bytes:
    return gzip.compress(text)


class Resp:
    def __init__(self, status=200, content=b"", headers=None, fail_after=None):
        self.status_code = status
        self._content = content
        self.headers = dict(headers or {})
        self.content = content
        self.fail_after = fail_after

    def __enter__(self):
        return self

    def __exit__(self, *_a):
        return None

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"{self.status_code} error", response=self)

    def iter_content(self, chunk_size):
        data = self._content
        if self.fail_after is not None:
            yield data[: self.fail_after]
            raise requests.ConnectionError("connection dropped")
        yield data


def _ok(payload, start=0, total=None):
    total = total or len(payload)
    if start:
        return Resp(206, payload[start:], {
            "Content-Range": f"bytes {start}-{total - 1}/{total}",
            "Content-Length": str(total - start)})
    return Resp(200, payload, {"Content-Length": str(total)})


@pytest.fixture()
def sleeps(monkeypatch):
    calls = []
    monkeypatch.setattr(fd.time, "sleep", lambda s: calls.append(s))
    return calls


def _manager(tmp_path, **kw):
    kw.setdefault("retries", 3)
    kw.setdefault("backoff_initial", 1)
    kw.setdefault("backoff_max", 8)
    return FastqDownloadManager(tmp_path / "out", RunDatabase(tmp_path / "runs.sqlite"), **kw)


def _script(monkeypatch, responses, seen=None):
    queue = list(responses)

    def fake_get(url, headers=None, **_kw):
        if seen is not None:
            seen.append(dict(headers or {}))
        item = queue.pop(0)
        if isinstance(item, Exception):
            raise item
        return item

    monkeypatch.setattr(fd.requests, "get", fake_get)
    return queue


URL = "https://ftp.example.org/vol1/fastq/SRR1/SRR1.fastq.gz"


# ---------------------------------------------------------------- Fix 1
def test_checksum_mismatch_in_finished_file_is_quarantined_and_repaired(tmp_path, monkeypatch):
    payload = _gz()
    md5 = hashlib.md5(payload).hexdigest()
    manager = _manager(tmp_path)
    target = tmp_path / "out" / "SRR1.fastq.gz"
    target.parent.mkdir(parents=True)
    bad = bytearray(payload)
    bad[len(bad) // 2] ^= 0xFF  # one flipped byte, same size
    target.write_bytes(bytes(bad))
    _script(monkeypatch, [_ok(payload)])
    result = manager._fetch_file(URL, target, md5, len(payload))
    assert result.read_bytes() == payload
    invalid = target.with_name(target.name + ".invalid")
    assert invalid.read_bytes() == bytes(bad)  # original preserved byte-for-byte
    note = json.loads(invalid.with_name(invalid.name + ".json").read_text())
    assert "checksum mismatch" in note["reason"] or "FASTQ" in note["reason"] or "compression" in note["reason"]
    assert manager._invalid_log()[0]["quarantined_as"] == invalid.name


def test_truncated_finished_file_is_quarantined_and_repaired(tmp_path, monkeypatch):
    payload = _gz()
    md5 = hashlib.md5(payload).hexdigest()
    manager = _manager(tmp_path)
    target = tmp_path / "out" / "SRR1.fastq.gz"
    target.parent.mkdir(parents=True)
    target.write_bytes(payload[:-9])
    _script(monkeypatch, [_ok(payload)])
    assert manager._fetch_file(URL, target, md5, len(payload)).read_bytes() == payload
    kept = list(target.parent.glob("SRR1.fastq.gz.invalid"))
    assert kept and kept[0].stat().st_size == len(payload) - 9
    assert "size mismatch" in manager._invalid_log()[0]["reason"]


def test_invalid_fastq_without_checksum_or_size_is_repaired(tmp_path, monkeypatch):
    payload = _gz()
    manager = _manager(tmp_path)
    target = tmp_path / "out" / "SRR1.fastq.gz"
    target.parent.mkdir(parents=True)
    target.write_bytes(gzip.compress(b"this is not fastq\n"))
    _script(monkeypatch, [_ok(payload)])
    assert manager._fetch_file(URL, target, "", None).read_bytes() == payload
    assert target.with_name("SRR1.fastq.gz.invalid").exists()


def test_existing_invalid_copies_are_never_overwritten(tmp_path, monkeypatch):
    payload = _gz()
    md5 = hashlib.md5(payload).hexdigest()
    manager = _manager(tmp_path)
    target = tmp_path / "out" / "SRR1.fastq.gz"
    target.parent.mkdir(parents=True)
    earlier = target.with_name("SRR1.fastq.gz.invalid")
    earlier.write_bytes(b"older evidence")
    target.write_bytes(b"newer garbage")
    _script(monkeypatch, [_ok(payload)])
    manager._fetch_file(URL, target, md5, len(payload))
    assert earlier.read_bytes() == b"older evidence"
    assert target.with_name("SRR1.fastq.gz.invalid.1").read_bytes() == b"newer garbage"


def test_replacement_must_validate_before_success_and_bad_copies_are_kept(tmp_path, monkeypatch):
    payload = _gz()
    md5 = hashlib.md5(payload).hexdigest()
    manager = _manager(tmp_path, retry_policy=RetryPolicy(verification_retries=1))
    target = tmp_path / "out" / "SRR1.fastq.gz"
    target.parent.mkdir(parents=True)
    corrupt = bytearray(payload)
    corrupt[10] ^= 0x55
    target.write_bytes(b"x" * len(payload))
    # both transfers deliver a same-size but wrong file
    _script(monkeypatch, [_ok(bytes(corrupt)), _ok(bytes(corrupt))])
    with pytest.raises(ValueError, match="checksum mismatch"):
        manager._fetch_file(URL, target, md5, len(payload))
    assert not target.exists()  # never reported as a good file
    kept = sorted(p.name for p in target.parent.iterdir() if "invalid" in p.name and not p.name.endswith(".json"))
    assert len(kept) == 3  # original + two failed transfers all preserved


def test_download_run_resume_repairs_previously_downloaded_corrupt_file(tmp_path, monkeypatch):
    payload = _gz()
    md5 = hashlib.md5(payload).hexdigest()
    record = {"run_accession": "SRR1", "library_layout": "SINGLE", "fastq_ftp": URL.replace("https://", ""),
              "fastq_md5": md5, "fastq_bytes": str(len(payload))}
    manager = _manager(tmp_path)
    _script(monkeypatch, [_ok(payload)])
    first = manager.download_run(record)
    assert first["status"] == "downloaded"
    path = tmp_path / "out"
    stored = [p for p in path.rglob("SRR1.fastq.gz")][0]
    stored.write_bytes(payload[: len(payload) // 2])  # simulated truncation between runs
    # a fresh manager = the pipeline resumed later
    again = FastqDownloadManager(tmp_path / "out", RunDatabase(tmp_path / "runs.sqlite"), retries=3)
    _script(monkeypatch, [_ok(payload)])
    result = again.download_run(record)
    assert result["status"] == "downloaded"
    assert result["reused"] is False
    assert result["recovered_from_invalid"] is True
    assert result["invalid_files"]
    assert stored.read_bytes() == payload
    assert stored.with_name("SRR1.fastq.gz.invalid").exists()


def test_interrupted_download_resumes_from_partial_file(tmp_path, monkeypatch, sleeps):
    payload = _gz(b"@r\nACGTACGT\n+\n!!!!!!!!\n" * 400)
    md5 = hashlib.md5(payload).hexdigest()
    manager = _manager(tmp_path)
    target = tmp_path / "out" / "SRR1.fastq.gz"
    seen = []
    cut = len(payload) // 3
    _script(monkeypatch, [Resp(200, payload, {"Content-Length": str(len(payload))}, fail_after=cut),
                          _ok(payload, start=cut)], seen)
    out = manager._fetch_file(URL, target, md5, len(payload))
    assert out.read_bytes() == payload
    assert "Range" not in seen[0]
    assert seen[1]["Range"] == f"bytes={cut}-"  # resumed, not restarted
    assert manager._trace().retries == 1


def test_pipeline_restart_resumes_after_killed_process(tmp_path, monkeypatch):
    payload = _gz(b"@r\nACGTACGT\n+\n!!!!!!!!\n" * 400)
    md5 = hashlib.md5(payload).hexdigest()
    target = tmp_path / "out" / "SRR1.fastq.gz"
    first = _manager(tmp_path, retries=1)
    cut = len(payload) // 2
    _script(monkeypatch, [Resp(200, payload, {"Content-Length": str(len(payload)),
                                              "ETag": '"v1"'}, fail_after=cut)])
    with pytest.raises(requests.ConnectionError):
        first._fetch_file(URL, target, md5, len(payload))
    stage = target.with_name("SRR1.fastq.download.gz.part")
    assert stage.stat().st_size == cut  # state left behind for the next process
    second = _manager(tmp_path, retries=2)
    seen = []
    _script(monkeypatch, [Resp(206, payload[cut:], {
        "Content-Range": f"bytes {cut}-{len(payload) - 1}/{len(payload)}",
        "Content-Length": str(len(payload) - cut), "ETag": '"v1"'})], seen)
    assert second._fetch_file(URL, target, md5, len(payload)).read_bytes() == payload
    assert seen[0]["Range"] == f"bytes={cut}-"
    assert seen[0]["If-Range"] == '"v1"'


# ---------------------------------------------------------------- Fix 2
def test_429_honours_retry_after_and_records_it(tmp_path, monkeypatch, sleeps):
    payload = _gz()
    md5 = hashlib.md5(payload).hexdigest()
    manager = _manager(tmp_path)
    target = tmp_path / "out" / "SRR1.fastq.gz"
    _script(monkeypatch, [Resp(429, b"slow down", {"Retry-After": "17"}), _ok(payload)])
    manager._fetch_file(URL, target, md5, len(payload))
    assert sleeps == [17.0]
    trace = manager._trace().summary()
    assert trace["retries"] == 1
    assert trace["events"][0]["status"] == 429 and trace["events"][0]["kind"] == "rate_limited"


def test_429_exponential_backoff_without_header_and_limit(tmp_path, monkeypatch, sleeps):
    manager = _manager(tmp_path, retry_policy=RetryPolicy(max_429_retries=3))
    target = tmp_path / "out" / "SRR1.fastq.gz"
    _script(monkeypatch, [Resp(429) for _ in range(10)])
    with pytest.raises(requests.HTTPError):
        manager._fetch_file(URL, target, "", None)
    assert sleeps == [1, 2, 4]  # exponential, capped by backoff_max, three retries only
    assert manager._trace().outcome.startswith("failed")
    assert manager._trace().last_status == 429


def test_retry_after_is_capped_and_http_dates_parsed():
    policy = RetryPolicy(retry_after_max=60)
    d = decide(429, {"Retry-After": "86400"}, "", 0, {}, policy)
    assert d.retry and d.delay == 60
    assert parse_retry_after(formatdate(usegmt=True, timeval=None)) is not None
    assert parse_retry_after("soon") is None


def test_transient_403_with_retry_after_is_retried(tmp_path, monkeypatch, sleeps):
    payload = _gz()
    md5 = hashlib.md5(payload).hexdigest()
    manager = _manager(tmp_path)
    target = tmp_path / "out" / "SRR1.fastq.gz"
    _script(monkeypatch, [Resp(403, b"", {"Retry-After": "5"}), Resp(403, b"", {"Retry-After": "5"}), _ok(payload)])
    manager._fetch_file(URL, target, md5, len(payload))
    assert sleeps == [5.0, 5.0]
    assert [e["kind"] for e in manager._trace().events] == ["transient_403", "transient_403"]


def test_403_with_rate_limit_text_is_retried_but_limited(tmp_path, monkeypatch, sleeps):
    manager = _manager(tmp_path, retry_policy=RetryPolicy(max_403_retries=2))
    target = tmp_path / "out" / "SRR1.fastq.gz"
    seen = []
    _script(monkeypatch, [Resp(403, b"Rate limit exceeded, try again later") for _ in range(9)], seen)
    with pytest.raises(requests.HTTPError):
        manager._fetch_file(URL, target, "", None)
    assert len(seen) == 3  # initial + two retries, then stop


def test_permanent_403_fails_clearly_without_excessive_retries(tmp_path, monkeypatch, sleeps):
    manager = _manager(tmp_path, retries=8)
    target = tmp_path / "out" / "SRR1.fastq.gz"
    seen = []
    _script(monkeypatch, [Resp(403, b"<html>Access Denied</html>") for _ in range(9)], seen)
    with pytest.raises(requests.HTTPError, match="403 forbidden"):
        manager._fetch_file(URL, target, "", None)
    assert len(seen) == 2  # a single confirmation retry, not eight
    trace = manager._trace()
    assert trace.last_status == 403 and "access error" in trace.outcome


def test_permanent_403_can_fail_on_first_response(tmp_path, monkeypatch, sleeps):
    manager = _manager(tmp_path, retry_policy=RetryPolicy(retry_403_unverified=0))
    seen = []
    _script(monkeypatch, [Resp(403, b"denied") for _ in range(5)], seen)
    with pytest.raises(requests.HTTPError):
        manager._fetch_file(URL, tmp_path / "out" / "SRR1.fastq.gz", "", None)
    assert len(seen) == 1 and sleeps == []


def test_403_after_earlier_success_on_same_host_counts_as_transient(tmp_path, monkeypatch, sleeps):
    p1, p2 = _gz(), _gz(b"@x\nAC\n+\n!!\n")
    manager = _manager(tmp_path, retry_policy=RetryPolicy(retry_403_unverified=0))
    _script(monkeypatch, [_ok(p1)])
    manager._fetch_file(URL, tmp_path / "out" / "a.fastq.gz", hashlib.md5(p1).hexdigest(), len(p1))
    _script(monkeypatch, [Resp(403, b"nope"), _ok(p2)])
    manager._fetch_file(URL.replace("SRR1", "SRR2"), tmp_path / "out" / "b.fastq.gz",
                        hashlib.md5(p2).hexdigest(), len(p2))
    assert manager._trace().events[-1]["reason"].endswith("same host succeeded in this run")


@pytest.mark.parametrize("status", [401, 404, 410])
def test_other_client_errors_are_not_retried(tmp_path, monkeypatch, sleeps, status):
    manager = _manager(tmp_path, retries=6)
    seen = []
    _script(monkeypatch, [Resp(status) for _ in range(7)], seen)
    with pytest.raises(requests.HTTPError):
        manager._fetch_file(URL, tmp_path / "out" / "SRR1.fastq.gz", "", None)
    assert len(seen) == 1


def test_retry_limits_come_from_config():
    policy = RetryPolicy.from_config({"max_429_retries": 9, "max_403_retries": 1,
                                      "retry_403_unverified": 0, "retry_after_max_seconds": 12,
                                      "max_verification_retries": 4}, backoff_initial=2, backoff_max=16)
    assert (policy.max_429_retries, policy.max_403_retries, policy.retry_403_unverified,
            policy.retry_after_max, policy.verification_retries) == (9, 1, 0, 12, 4)
    with pytest.raises(ValueError):
        RetryPolicy.from_config({"max_429_retries": -1})


def test_http_outcome_is_reported_in_download_result(tmp_path, monkeypatch, sleeps):
    payload = _gz()
    md5 = hashlib.md5(payload).hexdigest()
    record = {"run_accession": "SRR1", "library_layout": "SINGLE", "fastq_ftp": URL.replace("https://", ""),
              "fastq_md5": md5, "fastq_bytes": str(len(payload))}
    manager = _manager(tmp_path)
    _script(monkeypatch, [Resp(429, b"", {"Retry-After": "1"}), _ok(payload)])
    result = manager.download_run(record)
    assert result["status"] == "downloaded"
    assert result["http"]["retries"] == 1 and result["http"]["last_status"] in (200, 429)
    assert result["http"]["outcome"].startswith("success after 1")

    other = dict(record, run_accession="SRR2", fastq_ftp="other.example.net/x/SRR2.fastq.gz",
                 fastq_md5=hashlib.md5(b"z").hexdigest())
    _script(monkeypatch, [Resp(403, b"denied"), Resp(403, b"denied")])
    failed = manager.download_run(other)
    assert failed["status"] == "failed"
    assert failed["http"]["last_status"] == 403
    assert "403" in failed["error"]


# ------------------------------------------- pipeline resume through workflow.download_all
def _resume_world(tmp_path, monkeypatch):
    from modules.adapters import workflow
    from modules.adapters.reads import EnaReadsAdapter
    from modules.adapters.store import RecordStore
    payload = _gz(b"@r\nACGTACGT\n+\n!!!!!!!!\n" * 200)
    md5 = hashlib.md5(payload).hexdigest()
    row = {"run_accession": "SRR1", "library_layout": "SINGLE", "fastq_ftp": "ftp.example.org/vol1/SRR1.fastq.gz",
           "fastq_md5": md5, "fastq_bytes": str(len(payload)), "source_database": "ENA", "sample_accession": "SAMN1"}
    out = tmp_path / "res"
    ad = EnaReadsAdapter(manager_factory=lambda dest, db: FastqDownloadManager(dest, db, retries=2, backoff_initial=0, backoff_max=0))
    ad.configure({}, out / "raw_reads")
    store = RecordStore(tmp_path / "records.sqlite")
    store.begin_search()
    store.add_many([ad.to_record(row)], "ena")
    store.group_duplicates([])
    calls = []

    def fake_get(url, headers=None, **_kw):
        calls.append(url)
        return _ok(payload)
    monkeypatch.setattr(fd.requests, "get", fake_get)
    return workflow, store, ad, out, payload, calls


def _stored(out):
    return next((out / "raw_reads").rglob("SRR1.fastq.gz"))


def test_workflow_resume_repairs_a_truncated_download_by_size_check(tmp_path, monkeypatch):
    workflow, store, ad, out, payload, calls = _resume_world(tmp_path, monkeypatch)
    assert workflow.download_all(store, [ad], out, 1, False) == 0 and len(calls) == 1
    path = _stored(out)
    path.write_bytes(payload[:-20])                                   # truncated after the run (e.g. disk full / killed copy)
    assert workflow.download_all(store, [ad], out, 1, False) == 0
    assert len(calls) == 2 and path.read_bytes() == payload
    assert path.with_name("SRR1.fastq.gz.invalid").stat().st_size == len(payload) - 20
    rec = next(store.iter_records())
    assert rec.download_status == "DOWNLOADED"


def test_default_resume_verification_catches_a_same_size_corruption_and_size_mode_says_it_cannot(tmp_path, monkeypatch):
    workflow, store, ad, out, payload, calls = _resume_world(tmp_path, monkeypatch)
    workflow.download_all(store, [ad], out, 1, False)
    path = _stored(out)
    bad = bytearray(payload); bad[len(bad) // 2] ^= 0xFF
    path.write_bytes(bytes(bad))
    # explicit cheap mode: the flipped byte is invisible, and the report says so instead of claiming verification
    workflow.download_all(store, [ad], out, 1, False, verify_on_resume="size")
    assert len(calls) == 1 and path.read_bytes() == bytes(bad)
    assert store.resume_verification["mode"] == "size" and "SIZE ONLY" in store.resume_verification["note"]
    assert store.resume_verification["verified_by_size_only"] == 1 and store.resume_verification["verified_by_checksum"] == 0
    # default mode (checksum): detected, quarantined and repaired
    workflow.download_all(store, [ad], out, 1, False)
    assert len(calls) == 2 and path.read_bytes() == payload
    assert path.with_name("SRR1.fastq.gz.invalid").read_bytes() == bytes(bad)
    assert store.resume_verification["mode"] == "checksum" and store.resume_verification["checksum_mismatch"] == 1
    workflow.download_all(store, [ad], out, 1, False)
    assert store.resume_verification["verified_by_checksum"] == 1 and store.resume_verification["requeued"] == 0


def test_files_without_a_recorded_checksum_are_never_reported_as_verified(tmp_path, monkeypatch):
    workflow, store, ad, out, payload, calls = _resume_world(tmp_path, monkeypatch)
    workflow.download_all(store, [ad], out, 1, False)
    rec = next(store.iter_records())
    store.update(rec._id, checksum="")
    bad, rep = workflow.verify_downloads(store, "checksum")
    assert bad == [] and rep["content_not_verifiable"] == 1 and rep["verified_by_checksum"] == 0


def test_verify_on_resume_is_settable_per_run_on_the_command_line_and_validated():
    from modules.adapters import workflow
    args = workflow.build_parser().parse_args(["--verify-on-resume", "size"])
    assert workflow.load_config(args)["download"]["verify_on_resume"] == "size"
    with pytest.raises(SystemExit):
        workflow.build_parser().parse_args(["--verify-on-resume", "sometimes"])
    with pytest.raises(ValueError):
        workflow.verify_downloads(None, "sometimes")


def test_verify_on_resume_none_trusts_the_recorded_status(tmp_path, monkeypatch):
    workflow, store, ad, out, payload, calls = _resume_world(tmp_path, monkeypatch)
    workflow.download_all(store, [ad], out, 1, False)
    _stored(out).write_bytes(payload[:10])
    assert workflow.find_invalid_downloads(store, "none") == []
    assert len(workflow.find_invalid_downloads(store, "size")) == 1


def test_flipped_byte_inside_gzip_stream_is_a_validation_error_not_a_crash(tmp_path):
    data = bytearray(_gz(b"@r\nACGTACGT\n+\n!!!!!!!!\n" * 200))
    data[len(data) // 2] ^= 0xFF
    f = tmp_path / "x.fastq.gz"
    f.write_bytes(bytes(data))
    with pytest.raises(ValueError, match="integrity|Invalid FASTQ|FASTQ"):
        fd._validate_fastq(f)

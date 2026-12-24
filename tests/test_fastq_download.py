import gzip
import hashlib
import sqlite3
from pathlib import Path

import pytest
import requests

from pipeline.modules.database import RunDatabase
from pipeline.modules.fastq_download import FastqDownloadManager, _validate_fastq


def test_fastq_validator_checks_gzip_and_record_structure(tmp_path):
    good = tmp_path / "reads.fastq.gz"
    with gzip.open(good, "wb") as handle:
        handle.write(b"@read1\nACGT\n+\n!!!!\n")

    assert _validate_fastq(good) == 1


def test_fastq_validator_rejects_bad_record_structure(tmp_path):
    bad = tmp_path / "reads.fastq"
    bad.write_bytes(b"@read1\nACGT\nnot-a-separator\n!!!!\n")

    with pytest.raises(ValueError, match="separator"):
        _validate_fastq(bad)


def test_missing_fastq_links_are_reported_and_persisted(tmp_path):
    database = RunDatabase(tmp_path / "runs.sqlite")
    downloader = FastqDownloadManager(tmp_path / "data", database)

    result = downloader.download_run({"run_accession": "ERR1", "fastq_ftp": ""})

    assert result["status"] == "unavailable"
    assert database.get_download("ERR1")["status"] == "unavailable"


def test_search_cache_persists_with_expiration_window(tmp_path):
    database = RunDatabase(tmp_path / "runs.sqlite")
    records = [{"run_accession": "SRR1"}]

    database.set_search_cache("query", records)

    assert database.get_search_cache("query", ttl_hours=1) == records


def test_download_resumes_partial_gzip_file(monkeypatch, tmp_path):
    payload = gzip.compress(b"@read1\nACGT\n+\n!!!!\n")
    target = tmp_path / "reads.fastq.gz"
    partial = target.with_name(target.name + ".part")
    original_prefix = payload[:12]
    partial.write_bytes(original_prefix)
    requests_seen = []

    class Response:
        status_code = 206

        def __init__(self, content, start, end):
            self.content = content
            self.headers = {
                "Content-Range": f"bytes {start}-{end}/{len(payload)}",
                "Content-Length": str(len(content)),
                "ETag": '"stable"',
            }

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return None

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            yield self.content

    def fake_get(_url, headers, stream, timeout):
        requests_seen.append((dict(headers), timeout))
        value = headers["Range"]
        start_text, end_text = value.removeprefix("bytes=").split("-")
        start = int(start_text)
        end = int(end_text) if end_text else len(payload) - 1
        return Response(payload[start : end + 1], start, end)

    monkeypatch.setattr("pipeline.modules.fastq_download.requests.get", fake_get)
    manager = FastqDownloadManager(tmp_path / "out", RunDatabase(tmp_path / "runs.sqlite"))

    result = manager._fetch_file(
        "https://example.org/reads.fastq.gz",
        target,
        hashlib.md5(payload, usedforsecurity=False).hexdigest(),
        len(payload),
    )

    assert requests_seen[0][0] == {
        "Accept-Encoding": "identity",
        "Range": "bytes=0-11",
    }
    assert requests_seen[1][0] == {
        "Accept-Encoding": "identity",
        "Range": "bytes=12-",
        "If-Range": '"stable"',
    }
    assert requests_seen[1][1] == (30.0, 600.0)
    assert result.read_bytes() == payload
    assert partial.read_bytes() == original_prefix


def test_ignored_range_restarts_in_staging_and_keeps_original_partial(
    monkeypatch, tmp_path
):
    payload = gzip.compress(b"@read1\nACGT\n+\n!!!!\n")
    target = tmp_path / "reads.fastq.gz"
    partial = target.with_name(target.name + ".part")
    original_prefix = payload[:10]
    partial.write_bytes(original_prefix)
    calls = []

    class Response:
        def __init__(self, status, content, headers):
            self.status_code = status
            self.content = content
            self.headers = headers

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return None

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            yield self.content

    def fake_get(_url, headers, **_kwargs):
        calls.append(dict(headers))
        if headers.get("Range") == "bytes=0-9":
            return Response(
                206,
                payload[:10],
                {
                    "Content-Range": f"bytes 0-9/{len(payload)}",
                    "Content-Length": "10",
                    "ETag": '"stable"',
                },
            )
        return Response(
            200,
            payload,
            {"Content-Length": str(len(payload)), "ETag": '"stable"'},
        )

    monkeypatch.setattr("pipeline.modules.fastq_download.requests.get", fake_get)
    manager = FastqDownloadManager(
        tmp_path / "out", RunDatabase(tmp_path / "runs.sqlite"), retries=1
    )

    result = manager._fetch_file(
        "https://example.org/reads.fastq.gz",
        target,
        hashlib.md5(payload, usedforsecurity=False).hexdigest(),
        len(payload),
    )

    assert len(calls) == 2
    assert result.read_bytes() == payload
    assert partial.read_bytes() == original_prefix


def test_invalid_content_range_never_appends_and_restarts_safely(
    monkeypatch, tmp_path
):
    payload = gzip.compress(b"@read1\nACGT\n+\n!!!!\n")
    target = tmp_path / "reads.fastq.gz"
    partial = target.with_name(target.name + ".part")
    original_prefix = payload[:10]
    partial.write_bytes(original_prefix)
    calls = []

    class Response:
        def __init__(self, status, content, headers):
            self.status_code = status
            self.content = content
            self.headers = headers

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return None

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            yield self.content

    def fake_get(_url, headers, **_kwargs):
        calls.append(dict(headers))
        if headers.get("Range") == "bytes=0-9":
            return Response(
                206,
                payload[:10],
                {
                    "Content-Range": f"bytes 0-9/{len(payload)}",
                    "Content-Length": "10",
                    "ETag": '"stable"',
                },
            )
        if len(calls) == 2:
            return Response(
                206,
                payload[10:],
                {
                    "Content-Range": f"bytes 8-{len(payload)-1}/{len(payload)}",
                    "Content-Length": str(len(payload) - 10),
                    "ETag": '"stable"',
                },
            )
        return Response(
            200,
            payload,
            {"Content-Length": str(len(payload)), "ETag": '"stable"'},
        )

    monkeypatch.setattr("pipeline.modules.fastq_download.requests.get", fake_get)
    monkeypatch.setattr("pipeline.modules.fastq_download.time.sleep", lambda _s: None)
    manager = FastqDownloadManager(
        tmp_path / "out", RunDatabase(tmp_path / "runs.sqlite"), retries=2
    )

    result = manager._fetch_file(
        "https://example.org/reads.fastq.gz",
        target,
        hashlib.md5(payload, usedforsecurity=False).hexdigest(),
        len(payload),
    )

    assert len(calls) == 3
    assert calls[2] == {"Accept-Encoding": "identity"}
    assert result.read_bytes() == payload
    assert partial.read_bytes() == original_prefix


def test_download_retries_from_received_offset_and_records_timeouts(
    monkeypatch, tmp_path
):
    payload = gzip.compress(b"@read1\nACGT\n+\n!!!!\n")
    target = tmp_path / "reads.fastq.gz"
    calls = []

    class Response:
        def __init__(self, status, chunks, headers):
            self.status_code = status
            self.chunks = chunks
            self.headers = headers

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return None

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            for chunk in self.chunks:
                if isinstance(chunk, BaseException):
                    raise chunk
                yield chunk

    def fake_get(_url, headers, timeout, **_kwargs):
        calls.append((dict(headers), timeout))
        if len(calls) == 1:
            return Response(
                200,
                [payload[:8], requests.ConnectionError("intentional interruption")],
                {"Content-Length": str(len(payload)), "ETag": '"stable"'},
            )
        start = int(headers["Range"].removeprefix("bytes=").split("-")[0])
        return Response(
            206,
            [payload[start:]],
            {
                "Content-Range": f"bytes {start}-{len(payload)-1}/{len(payload)}",
                "Content-Length": str(len(payload) - start),
                "ETag": '"stable"',
            },
        )

    monkeypatch.setattr("pipeline.modules.fastq_download.requests.get", fake_get)
    monkeypatch.setattr("pipeline.modules.fastq_download.time.sleep", lambda _s: None)
    manager = FastqDownloadManager(
        tmp_path / "out",
        RunDatabase(tmp_path / "runs.sqlite"),
        retries=2,
        connect_timeout=7,
        read_timeout=19,
        backoff_initial=0,
        backoff_max=0,
    )

    result = manager._fetch_file(
        "https://example.org/reads.fastq.gz",
        target,
        hashlib.md5(payload, usedforsecurity=False).hexdigest(),
        len(payload),
    )

    assert calls[0][1] == calls[1][1] == (7.0, 19.0)
    assert calls[1][0]["Range"] == "bytes=8-"
    assert calls[1][0]["If-Range"] == '"stable"'
    assert result.read_bytes() == payload
    assert not list(tmp_path.glob("*.download*.part"))


def test_download_timeout_and_backoff_configuration_is_validated(tmp_path):
    database = RunDatabase(tmp_path / "runs.sqlite")
    with pytest.raises(ValueError, match="timeouts must be positive"):
        FastqDownloadManager(tmp_path / "out", database, read_timeout=0)
    with pytest.raises(ValueError, match="backoff settings"):
        FastqDownloadManager(
            tmp_path / "out", database, backoff_initial=10, backoff_max=1
        )


def test_download_retries_when_content_length_is_short(monkeypatch, tmp_path):
    payload = gzip.compress(b"@read1\nACGT\n+\n!!!!\n")
    target = tmp_path / "reads.fastq.gz"
    calls = []

    class Response:
        def __init__(self, status, chunks, headers):
            self.status_code = status
            self.chunks = chunks
            self.headers = headers

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return None

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            for chunk in self.chunks:
                if isinstance(chunk, BaseException):
                    raise chunk
                yield chunk

    def fake_get(_url, headers, **_kwargs):
        calls.append(dict(headers))
        if len(calls) == 1:
            return Response(
                200,
                [payload[:9], requests.ConnectionError("reset")],
                {"Content-Length": str(len(payload)), "ETag": '"stable"'},
            )
        start = int(headers["Range"].removeprefix("bytes=").split("-")[0])
        return Response(
            206,
            [payload[start:]],
            {
                "Content-Range": f"bytes {start}-{len(payload)-1}/{len(payload)}",
                "Content-Length": str(len(payload) - start),
                "ETag": '"stable"',
            },
        )

    monkeypatch.setattr("pipeline.modules.fastq_download.requests.get", fake_get)
    monkeypatch.setattr("pipeline.modules.fastq_download.time.sleep", lambda _s: None)
    manager = FastqDownloadManager(
        tmp_path / "out", RunDatabase(tmp_path / "runs.sqlite"), retries=2
    )

    result = manager._fetch_file(
        "https://example.org/reads.fastq.gz",
        target,
        hashlib.md5(payload, usedforsecurity=False).hexdigest(),
        len(payload),
    )

    assert len(calls) == 2
    assert calls[1]["Range"] == "bytes=9-"
    assert result.read_bytes() == payload


def test_database_migrates_existing_download_table(tmp_path):
    path = tmp_path / "legacy.sqlite"
    with sqlite3.connect(path) as connection:
        connection.execute(
            """CREATE TABLE downloads (
                run_accession TEXT PRIMARY KEY,
                status TEXT NOT NULL,
                paths_json TEXT NOT NULL DEFAULT '[]',
                error TEXT NOT NULL DEFAULT '',
                updated_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
            )"""
        )

    database = RunDatabase(path)
    database.set_download("ERR2", "downloaded", ["/tmp/read.fastq.gz"], checksums=["abc"])

    assert database.get_download("ERR2")["checksums"] == ["abc"]


def test_database_indexes_run_and_status_queries(tmp_path):
    path = tmp_path / "indexed.sqlite"
    RunDatabase(path)
    with sqlite3.connect(path) as connection:
        run_indexes = {
            row[1] for row in connection.execute("PRAGMA index_list(runs)")
        }
        download_indexes = {
            row[1] for row in connection.execute("PRAGMA index_list(downloads)")
        }
        event_indexes = {
            row[1]
            for row in connection.execute("PRAGMA index_list(run_status_events)")
        }

    assert "idx_runs_updated_at" in run_indexes
    assert "idx_downloads_status" in download_indexes
    assert "idx_run_status_accession_time" in event_indexes


def test_sra_fallback_is_used_when_ena_url_is_expired(monkeypatch, tmp_path):
    class ExpiredResponse:
        status_code = 403

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return None

        def raise_for_status(self):
            raise requests.HTTPError("expired URL")

    class Converter:
        def convert(self, record):
            path = tmp_path / "converted.fastq.gz"
            with gzip.open(path, "wb") as handle:
                handle.write(b"@read1\nACGT\n+\n!!!!\n")
            return {
                "status": "downloaded",
                "paths": [str(path)],
                "checksums": ["verified"],
                "conversion_source": "ncbi_sra",
                "conversion_log": "/tmp/SRR3.log",
                "sra_archive": "/tmp/SRR3.sra",
            }

    monkeypatch.setattr(
        "pipeline.modules.fastq_download.requests.get",
        lambda *_args, **_kwargs: ExpiredResponse(),
    )
    database = RunDatabase(tmp_path / "runs.sqlite")
    manager = FastqDownloadManager(
        tmp_path / "out", database, retries=1, sra_converter=Converter()
    )

    result = manager.download_run(
        {
            "run_accession": "SRR3",
            "fastq_ftp": "https://example.org/expired.fastq.gz",
            "library_layout": "SINGLE",
        }
    )

    assert result["status"] == "downloaded"
    assert result["download_source"] == "ncbi_sra"
    assert database.get_download("SRR3")["status"] == "downloaded"
    assert database.get_download("SRR3")["source"] == "ncbi_sra"
    assert [event["status"] for event in database.get_status_history("SRR3")] == [
        "DOWNLOADING",
        "DOWNLOADED",
        "VALIDATED",
    ]


def test_fastq_validator_rejects_truncated_gzip_and_zero_byte_file(tmp_path):
    truncated = tmp_path / "truncated.fastq.gz"
    truncated.write_bytes(gzip.compress(b"@read1\nACGT\n+\n!!!!\n")[:-5])
    zero = tmp_path / "zero.fastq"
    zero.write_bytes(b"")

    with pytest.raises(ValueError, match="integrity"):
        _validate_fastq(truncated)
    with pytest.raises(ValueError, match="structure"):
        _validate_fastq(zero)


def test_direct_download_reuses_validated_existing_run_without_network(
    monkeypatch, tmp_path
):
    payload = gzip.compress(b"@read1\nACGT\n+\n!!!!\n")
    target = tmp_path / "existing.fastq.gz"
    target.write_bytes(payload)
    database = RunDatabase(tmp_path / "runs.sqlite")
    database.set_download(
        "ERR4",
        "downloaded",
        [str(target)],
        checksums=[hashlib.md5(target.read_bytes(), usedforsecurity=False).hexdigest()],
        source="ENA",
    )
    manager = FastqDownloadManager(tmp_path / "out", database)
    monkeypatch.setattr(
        "pipeline.modules.fastq_download.requests.get",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            AssertionError("validated duplicate should not download again")
        ),
    )

    result = manager.download_run(
        {
            "run_accession": "ERR4",
            "fastq_ftp": "https://example.org/existing.fastq.gz",
            "library_layout": "SINGLE",
        }
    )

    assert result["status"] == "downloaded"
    assert result["paths"] == [str(target)]
    assert result["download_source"] == "ENA"
    assert result["reused"] is True


def test_identical_fastq_file_is_reused_across_distinct_runs(monkeypatch, tmp_path):
    payload = gzip.compress(b"@read1\nACGT\n+\n!!!!\n")
    checksum = hashlib.md5(payload, usedforsecurity=False).hexdigest()
    calls = []

    class Response:
        status_code = 200

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return None

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            yield payload

    def fake_get(*_args, **_kwargs):
        calls.append(True)
        return Response()

    monkeypatch.setattr("pipeline.modules.fastq_download.requests.get", fake_get)
    database = RunDatabase(tmp_path / "runs.sqlite")
    manager = FastqDownloadManager(tmp_path / "out", database, threads=1)
    base = {
        "country": "Kenya",
        "organism": "Example species",
        "library_layout": "SINGLE",
        "fastq_ftp": "https://example.org/shared.fastq.gz",
        "fastq_md5": checksum,
        "fastq_bytes": str(len(payload)),
    }

    first = manager.download_run({**base, "run_accession": "ERR1"})
    second = manager.download_run({**base, "run_accession": "ERR2"})

    assert first["status"] == second["status"] == "downloaded"
    assert first["paths"] == second["paths"]
    assert len(calls) == 1
    assert database.get_run_files("ERR1")[0]["path"] == first["paths"][0]
    assert database.get_run_files("ERR2")[0]["path"] == first["paths"][0]


def test_download_retries_connection_error_and_persists_failed_record(
    monkeypatch, tmp_path
):
    calls = []

    def broken_get(*_args, **_kwargs):
        calls.append(1)
        raise requests.ConnectionError("interrupted")

    monkeypatch.setattr("pipeline.modules.fastq_download.requests.get", broken_get)
    monkeypatch.setattr("pipeline.modules.fastq_download.time.sleep", lambda _seconds: None)
    database = RunDatabase(tmp_path / "runs.sqlite")
    manager = FastqDownloadManager(tmp_path / "out", database, retries=2)

    result = manager.download_run(
        {
            "run_accession": "ERR5",
            "fastq_ftp": "https://example.org/reads.fastq.gz",
            "library_layout": "SINGLE",
        }
    )

    assert result["status"] == "failed"
    assert len(calls) == 2
    assert database.get_download("ERR5")["status"] == "failed"


@pytest.mark.parametrize(
    ("links", "payloads", "error"),
    [
        (
            "https://example.org/run_1.fastq.gz",
            [b"@r\nAC\n+\n!!\n"],
            "both files",
        ),
        (
            "https://example.org/run_1.fastq.gz;https://example.org/run_2.fastq.gz",
            [
                b"@r1\nAC\n+\n!!\n",
                b"@r2\nAC\n+\n!!\n@r3\nGT\n+\n!!\n",
            ],
            "different read counts",
        ),
    ],
)
def test_download_rejects_missing_or_mismatched_paired_reads(
    monkeypatch, tmp_path, links, payloads, error
):
    class Response:
        status_code = 200

        def __init__(self, content):
            self.content = gzip.compress(content)

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return None

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            yield self.content

    content_by_url = {
        f"https://example.org/run_{index}.fastq.gz": payload
        for index, payload in enumerate(payloads, start=1)
    }
    monkeypatch.setattr(
        "pipeline.modules.fastq_download.requests.get",
        lambda url, **_kwargs: Response(content_by_url[url]),
    )
    manager = FastqDownloadManager(
        tmp_path / "out", RunDatabase(tmp_path / "runs.sqlite"), retries=1
    )

    result = manager.download_run(
        {
            "run_accession": "ERR6",
            "fastq_ftp": links,
            "library_layout": "PAIRED",
        }
    )

    assert result["status"] == "failed"
    assert error in result["error"]


def test_paired_download_ignores_additional_nonmate_file_and_keeps_checksums_aligned(
    monkeypatch, tmp_path
):
    payloads = {
        "https://example.org/run.fastq.gz": gzip.compress(b"@extra\nA\n+\n!\n"),
        "https://example.org/run_1.fastq.gz": gzip.compress(b"@r1\nAC\n+\n!!\n"),
        "https://example.org/run_2.fastq.gz": gzip.compress(b"@r2\nAC\n+\n!!\n"),
    }

    class Response:
        status_code = 200

        def __init__(self, content):
            self.content = content

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return None

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            yield self.content

    monkeypatch.setattr(
        "pipeline.modules.fastq_download.requests.get",
        lambda url, **_kwargs: Response(payloads[url]),
    )
    manager = FastqDownloadManager(
        tmp_path / "out", RunDatabase(tmp_path / "runs.sqlite")
    )
    ordered_urls = list(payloads)
    result = manager.download_run(
        {
            "run_accession": "ERR7",
            "library_layout": "PAIRED",
            "fastq_ftp": ";".join(ordered_urls),
            "fastq_md5": ";".join(
                hashlib.md5(payloads[url], usedforsecurity=False).hexdigest()
                for url in ordered_urls
            ),
            "fastq_bytes": ";".join(
                str(len(payloads[url])) for url in ordered_urls
            ),
        }
    )

    assert result["status"] == "downloaded"
    assert {Path(path).name for path in result["paths"]} == {
        "run_1.fastq.gz",
        "run_2.fastq.gz",
    }


def test_paired_download_validates_all_lane_fastq_pairs(monkeypatch, tmp_path):
    payloads = {
        f"https://example.org/run_{read}_{lane:03d}.fastq.gz": gzip.compress(
            f"@read{lane}\nAC\n+\n!!\n".encode()
        )
        for lane in (1, 2)
        for read in (1, 2)
    }

    class Response:
        status_code = 200

        def __init__(self, content):
            self.content = content

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return None

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            yield self.content

    monkeypatch.setattr(
        "pipeline.modules.fastq_download.requests.get",
        lambda url, **_kwargs: Response(payloads[url]),
    )
    manager = FastqDownloadManager(
        tmp_path / "out", RunDatabase(tmp_path / "runs.sqlite")
    )
    result = manager.download_run(
        {
            "run_accession": "ERR8",
            "library_layout": "PAIRED",
            "fastq_ftp": ";".join(payloads),
        }
    )

    assert result["status"] == "downloaded"
    assert len(result["paths"]) == 4
    assert {Path(path).name for path in result["paths"]} == {
        "run_1_001.fastq.gz",
        "run_2_001.fastq.gz",
        "run_1_002.fastq.gz",
        "run_2_002.fastq.gz",
    }
    assert len(manager.database.get_run_files("ERR8")) == 4


def test_single_end_run_supports_multiple_files_and_reuses_all(monkeypatch, tmp_path):
    payloads = {
        f"https://example.org/run_part{index}.fastq.gz": gzip.compress(
            f"@read{index}\nAC\n+\n!!\n".encode()
        )
        for index in (1, 2)
    }
    calls = []

    class Response:
        status_code = 200

        def __init__(self, content):
            self.content = content

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return None

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            yield self.content

    def fake_get(url, **_kwargs):
        calls.append(url)
        return Response(payloads[url])

    monkeypatch.setattr("pipeline.modules.fastq_download.requests.get", fake_get)
    manager = FastqDownloadManager(
        tmp_path / "out", RunDatabase(tmp_path / "runs.sqlite")
    )
    record = {
        "run_accession": "ERR9",
        "library_layout": "SINGLE",
        "fastq_ftp": ";".join(payloads),
    }

    first = manager.download_run(record)
    second = manager.download_run(record)

    assert first["status"] == second["status"] == "downloaded"
    assert len(first["paths"]) == 2
    assert second["paths"] == first["paths"]
    assert len(calls) == 2


def test_sra_converted_files_are_registered_in_physical_file_manifest(tmp_path):
    paths = []
    for read in (1, 2):
        path = tmp_path / f"SRR900_{read}.fastq.gz"
        with gzip.open(path, "wb") as handle:
            handle.write(f"@read{read}\nAC\n+\n!!\n".encode())
        paths.append(str(path))

    class Converter:
        def convert(self, _record):
            return {"status": "downloaded", "paths": paths}

    database = RunDatabase(tmp_path / "runs.sqlite")
    manager = FastqDownloadManager(
        tmp_path / "out", database, sra_converter=Converter()
    )
    result = manager.download_run(
        {"run_accession": "SRR900", "library_layout": "PAIRED"}
    )

    assert result["status"] == "downloaded"
    manifest = database.get_run_files("SRR900")
    assert len(manifest) == 2
    assert {entry["status"] for entry in manifest} == {"downloaded"}
    assert {entry["path"] for entry in manifest} == set(paths)


def test_run_database_uses_wal_and_survives_concurrent_writers(tmp_path):
    import concurrent.futures

    database = RunDatabase(tmp_path / "runs.sqlite")
    with database._connect() as connection:
        assert connection.execute("PRAGMA journal_mode").fetchone()[0].lower() == "wal"

    def write(i):
        accession = f"ERR{i}"
        database.set_download(accession, "downloading", [], "", [], source="ENA")
        database.record_statuses([(accession, "DOWNLOADING", None)])
        database.set_download(accession, "downloaded", [f"/x/{accession}.fastq.gz"], "", ["md5"], source="ENA")

    with concurrent.futures.ThreadPoolExecutor(max_workers=16) as pool:
        list(pool.map(write, range(200)))
    assert database.get_download("ERR199")["status"] == "downloaded"
    assert database.get_download("ERR0")["status"] == "downloaded"


def test_database_error_while_recording_a_failure_does_not_abort_the_batch(tmp_path, monkeypatch):
    database = RunDatabase(tmp_path / "runs.sqlite")
    manager = FastqDownloadManager(tmp_path / "out", database, threads=2)

    def boom(record):
        raise sqlite3.OperationalError("database is locked")

    def locked(*args, **kwargs):
        raise sqlite3.OperationalError("database is locked")

    monkeypatch.setattr(manager, "download_run", boom)
    monkeypatch.setattr(database, "set_download", locked)
    monkeypatch.setattr(database, "record_statuses", locked)
    results = manager.download_all([{"run_accession": "ERR1"}, {"run_accession": "ERR2"}])

    assert sorted(r["run_accession"] for r in results) == ["ERR1", "ERR2"]
    assert all(r["status"] == "failed" and "database is locked" in r["error"] for r in results)

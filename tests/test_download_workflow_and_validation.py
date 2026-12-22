import gzip
import hashlib
import io
import json
import sqlite3
from pathlib import Path

import pandas as pd
import pytest
import requests

from pipeline import pipeline as pipeline_module
from pipeline.modules.database import RunDatabase
from pipeline.modules.discovery import SequenceRepositoryClient
from pipeline.modules.fastq_download import (
    FastqDownloadManager,
    _fastq_sources,
    build_run_directory,
)
from pipeline.modules.sra_conversion import SraFastqConverter


def _gz_fastq(content: bytes = b"@read1\nACGT\n+\n!!!!\n") -> bytes:
    buf = io.BytesIO()
    with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0) as handle:
        handle.write(content)
    return buf.getvalue()


def _base_config(tmp_path: Path) -> dict:
    return {
        "ncbi": {"email": "", "api_key": "", "max_retries": 1},
        "organism": {"names": [], "taxids": [562], "all_organisms": False},
        "geography": {},
        "search": {
            "sources": ["ENA"],
            "discovery_mode": "bounded",
            "library_strategy": "WGS",
            "library_layout": "ANY",
            "platforms": [],
            "instrument_models": [],
            "max_results": 10,
            "cache_ttl_hours": 24,
            "exclude_missing_fastq": False,
        },
        "filters": {},
        "date_filter": {"field": "collection", "missing": "exclude"},
        "download": {
            "threads": 1,
            "max_retries": 2,
            "connect_timeout_seconds": 5,
            "read_timeout_seconds": 10,
            "backoff_initial_seconds": 0,
            "backoff_max_seconds": 0,
            "ncbi_fallback": False,
            "auto_approve": False,
        },
        "output": {
            "base_dir": str(tmp_path),
            "log_dir": "logs",
            "directory_structure": "{continent}/{country}/{organism}/FASTQ",
        },
    }


def test_pipeline_download_workflow_fixes_discovered_count_and_preserves_duplicates(
    monkeypatch, tmp_path
):
    payload = _gz_fastq()
    md5 = hashlib.md5(payload, usedforsecurity=False).hexdigest()
    records = [
        {
            "run_accession": "ERR1",
            "biosample_accession": "SAME1",
            "organism": "Escherichia coli",
            "taxid": "562",
            "country": "Kenya",
            "library_strategy": "WGS",
            "library_layout": "SINGLE",
            "sequencing_platform": "ILLUMINA",
            "fastq_ftp": "https://example.org/ERR1.fastq.gz",
            "fastq_md5": md5,
            "fastq_bytes": str(len(payload)),
            "source_database": "ENA",
            "source_databases": ["ENA"],
        },
        {
            "run_accession": "ERR2",
            "biosample_accession": "SAME1",
            "organism": "Escherichia coli",
            "taxid": "562",
            "country": "Germany",
            "library_strategy": "WGS",
            "library_layout": "SINGLE",
            "sequencing_platform": "ILLUMINA",
            "fastq_ftp": "https://example.org/ERR2.fastq.gz",
            "fastq_md5": md5,
            "fastq_bytes": str(len(payload)),
            "source_database": "ENA",
            "source_databases": ["ENA"],
        },
    ]

    def fake_search(_client, config, _taxids, **_kwargs):
        _client.last_search_stats = {
            "requested_max_unique_runs": config["search"]["max_results"],
            "provider_records_retrieved": {"ENA": 2, "NCBI": 0},
            "provider_pages_requested": {"ENA": 1, "NCBI": 0},
            "provider_api_requests": {"ENA": 1, "NCBI": 0},
            "duplicate_run_records_reconciled": 0,
            "unique_canonical_runs_before_limit": 2,
            "unique_canonical_runs_returned": 2,
            "metadata_retrieval_failures": 0,
            "provider_limit_reached": {"ENA": False, "NCBI": False},
            "discovery_complete": True,
            "cached": False,
        }
        return records

    class FakeResp:
        status_code = 200
        headers = {"Content-Length": str(len(payload))}

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return None

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            yield payload

    monkeypatch.setattr(SequenceRepositoryClient, "search", fake_search)
    monkeypatch.setattr(
        "pipeline.modules.fastq_download.requests.get",
        lambda *_a, **_kw: FakeResp(),
    )

    config = _base_config(tmp_path)
    config["geography"] = {"countries": ["Kenya"]}
    args = pipeline_module._parser().parse_args(["search", "--download", "--yes"])

    assert pipeline_module.run_pipeline(config, args) == 0

    qc = json.loads((tmp_path / "reports" / "qc_summary.json").read_text())
    assert qc["total_datasets_discovered"] == 2
    assert qc["total_matching_runs"] == 1
    assert qc["downloaded_successfully"] == 1
    assert (tmp_path / "metadata" / "downloaded_metadata.csv").is_file()
    downloaded_df = pd.read_csv(tmp_path / "metadata" / "downloaded_metadata.csv")
    assert list(downloaded_df["run_accession"]) == ["ERR1"]
    assert (tmp_path / "reports" / "potential_biosample_duplicates.csv").is_file()
    plan_files = list((tmp_path / "reports").glob("download_plan_*.json"))
    summary_files = list((tmp_path / "reports").glob("download_summary_*.json"))
    assert len(plan_files) == 1
    assert len(summary_files) == 1
    summary = json.loads(summary_files[0].read_text())
    assert summary["downloaded"] == 1


def test_download_requires_explicit_approval_unless_auto_approve_or_yes(
    monkeypatch, tmp_path
):
    database = RunDatabase(tmp_path / "database" / "runs.sqlite")
    search_id = database.save_search(
        {"organism": {"taxids": [562]}},
        [
            {
                "run_accession": "ERR1",
                "organism": "Escherichia coli",
                "country": "Kenya",
                "library_layout": "SINGLE",
                "fastq_ftp": "https://example.org/ERR1.fastq.gz",
            }
        ],
    )
    config = _base_config(tmp_path)

    # Non-TTY without --yes and auto_approve=False must raise.
    monkeypatch.setattr("pipeline.pipeline.sys.stdin.isatty", lambda: False)
    args = pipeline_module._parser().parse_args(["download", "--search-id", search_id])
    with pytest.raises(ValueError, match="explicit approval"):
        pipeline_module._run_saved_command(config, args)

    # Interactive TTY declining confirmation must cancel cleanly.
    monkeypatch.setattr("pipeline.pipeline.sys.stdin.isatty", lambda: True)
    monkeypatch.setattr("builtins.input", lambda _prompt: "n")
    monkeypatch.setattr(
        "pipeline.modules.fastq_download.requests.get",
        lambda *_a, **_kw: (_ for _ in ()).throw(
            AssertionError("download should not start when user declines")
        ),
    )
    assert pipeline_module._run_saved_command(config, args) == 0

    # Deliberately configured auto_approve=True proceeds without --yes.
    payload = _gz_fastq()

    class FakeResp:
        status_code = 200
        headers = {"Content-Length": str(len(payload))}

        def __enter__(self):
            return self

        def __exit__(self, *_a):
            return None

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            yield payload

    monkeypatch.setattr("pipeline.modules.fastq_download.requests.get", lambda *_a, **_kw: FakeResp())
    config["download"]["auto_approve"] = True
    assert pipeline_module._run_saved_command(config, args) == 0
    assert database.get_download("ERR1")["status"] == "downloaded"


def test_select_runs_file_retry_failed_and_force_redownload(monkeypatch, tmp_path):
    payload = _gz_fastq()
    md5 = hashlib.md5(payload, usedforsecurity=False).hexdigest()
    database = RunDatabase(tmp_path / "database" / "runs.sqlite")
    records = [
        {
            "run_accession": "ERR1",
            "organism": "Escherichia coli",
            "continent": "Africa",
            "country": "Kenya",
            "library_layout": "SINGLE",
            "fastq_ftp": "https://example.org/ERR1.fastq.gz",
            "fastq_md5": md5,
            "fastq_bytes": str(len(payload)),
        },
        {
            "run_accession": "ERR2",
            "organism": "Escherichia coli",
            "continent": "Africa",
            "country": "Kenya",
            "library_layout": "SINGLE",
            "fastq_ftp": "https://example.org/ERR2.fastq.gz",
            "fastq_md5": md5,
            "fastq_bytes": str(len(payload)),
        },
    ]
    search_id = database.save_search({"organism": {"taxids": [562]}}, records)

    # Pre-mark ERR1 as downloaded with a real valid file.
    existing_path = tmp_path / "Africa" / "Kenya" / "Escherichia_coli" / "FASTQ" / "ERR1.fastq.gz"
    existing_path.parent.mkdir(parents=True, exist_ok=True)
    existing_path.write_bytes(payload)
    database.set_download("ERR1", "downloaded", [str(existing_path)], checksums=[md5])
    database.set_download("ERR2", "failed", [], "network timeout", [])

    requested_urls = []

    class FakeResp:
        status_code = 200
        headers = {"Content-Length": str(len(payload))}

        def __enter__(self):
            return self

        def __exit__(self, *_a):
            return None

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            yield payload

    def fake_get(url, **_kwargs):
        requested_urls.append(url)
        return FakeResp()

    monkeypatch.setattr("pipeline.modules.fastq_download.requests.get", fake_get)

    # --retry-failed skips ERR1 and downloads ERR2 only.
    config = _base_config(tmp_path)
    args = pipeline_module._parser().parse_args(
        ["download", "--search-id", search_id, "--retry-failed", "--yes"]
    )
    assert pipeline_module._run_saved_command(config, args) == 0
    assert requested_urls == ["https://example.org/ERR2.fastq.gz"]

    # --select-runs-file + --force-redownload re-downloads ERR1.
    requested_urls.clear()
    sel_file = tmp_path / "selected.csv"
    pd.DataFrame([{"run_accession": "ERR1"}]).to_csv(sel_file, index=False)
    args_force = pipeline_module._parser().parse_args(
        [
            "download",
            "--latest",
            "--select-runs-file",
            str(sel_file),
            "--force-redownload",
            "--yes",
        ]
    )
    assert pipeline_module._run_saved_command(_base_config(tmp_path), args_force) == 0
    assert requested_urls == ["https://example.org/ERR1.fastq.gz"]


def test_saved_download_updates_metadata_reports_and_validate_catches_corruption(
    monkeypatch, tmp_path, capsys
):
    payload = _gz_fastq()
    md5 = hashlib.md5(payload, usedforsecurity=False).hexdigest()
    database = RunDatabase(tmp_path / "database" / "runs.sqlite")
    search_id = database.save_search(
        {"organism": {"taxids": [562]}},
        [
            {
                "run_accession": "ERR10",
                "organism": "Escherichia coli",
                "continent": "Africa",
                "country": "Kenya",
                "library_layout": "SINGLE",
                "fastq_ftp": "https://example.org/ERR10.fastq.gz",
                "fastq_md5": md5,
                "fastq_bytes": str(len(payload)),
            }
        ],
    )

    class FakeResp:
        status_code = 200
        headers = {"Content-Length": str(len(payload))}

        def __enter__(self):
            return self

        def __exit__(self, *_a):
            return None

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            yield payload

    monkeypatch.setattr("pipeline.modules.fastq_download.requests.get", lambda *_a, **_kw: FakeResp())
    config = _base_config(tmp_path)
    dl_args = pipeline_module._parser().parse_args(["download", "--latest", "--yes"])
    assert pipeline_module._run_saved_command(config, dl_args) == 0

    qc = json.loads((tmp_path / "reports" / "qc_summary.json").read_text())
    assert qc["downloaded_successfully"] == 1
    meta = pd.read_csv(tmp_path / "metadata" / "all_runs_metadata.csv")
    assert meta.loc[0, "download_status"] == "downloaded"

    # Validate passes while file is intact.
    capsys.readouterr()
    val_args = pipeline_module._parser().parse_args(["validate", "--latest"])
    assert pipeline_module._run_saved_command(config, val_args) == 0
    val_summary = json.loads(capsys.readouterr().out)
    assert val_summary["valid"] == 1
    assert val_summary["invalid_or_missing"] == 0

    # Corrupt file on disk and verify validate detects and records failure.
    dl_path = Path(database.get_download("ERR10")["paths"][0])
    dl_path.write_bytes(b"corrupt-bytes")
    assert pipeline_module._run_saved_command(config, val_args) == 0
    val_summary_corrupt = json.loads(capsys.readouterr().out)
    assert val_summary_corrupt["valid"] == 0
    assert val_summary_corrupt["invalid_or_missing"] == 1
    assert database.get_download("ERR10")["status"] == "failed"



def test_sra_validation_ignores_ena_repository_md5_and_size(tmp_path):
    from pipeline.modules.fastq_download import validate_downloaded_runs

    payload = _gz_fastq()
    actual_md5 = hashlib.md5(payload, usedforsecurity=False).hexdigest()

    sra_dir = tmp_path / "SRR_TEST" / "NCBI_SRA"
    sra_dir.mkdir(parents=True)
    fastq_path = sra_dir / "SRR_TEST.fastq.gz"
    fastq_path.write_bytes(payload)

    database = RunDatabase(tmp_path / "runs.sqlite")
    database.set_download(
        "SRR_TEST",
        "downloaded",
        [str(fastq_path)],
        checksums=[actual_md5],
        source="ncbi_sra",
    )

    # These values describe the original ENA file, not the SRA-converted FASTQ.
    record = {
        "run_accession": "SRR_TEST",
        "library_layout": "SINGLE",
        "fastq_ftp": "https://example.org/original.fastq.gz",
        "fastq_md5": "00000000000000000000000000000000",
        "fastq_bytes": "999999999",
    }

    result = validate_downloaded_runs([record], database)

    assert result[0]["valid"] is True
    assert result[0]["validation_status"] == "valid"
    assert result[0]["error"] == ""

    saved = database.get_download("SRR_TEST")
    assert saved["status"] == "downloaded"
    assert saved["source"] == "ncbi_sra"
    assert saved["checksums"] == [actual_md5]


def test_configurable_directory_structure_for_ena_and_sra(monkeypatch, tmp_path):
    record = {
        "run_accession": "ERR55",
        "continent": "Africa",
        "country": "Ethiopia",
        "organism": "Acinetobacter baumannii",
        "platform_family": "ILLUMINA",
        "library_layout": "PAIRED",
        "bioproject_accession": "PRJNA123",
        "biosample_accession": "SAMN456",
        "collection_date": "2023-05-01",
    }
    assert build_run_directory(tmp_path, record, "flat") == tmp_path / "FASTQ"
    assert (
        build_run_directory(tmp_path, record, "platform")
        == tmp_path / "ILLUMINA" / "PAIRED" / "Acinetobacter_baumannii" / "FASTQ"
    )
    assert (
        build_run_directory(tmp_path, record, "{year}/{bioproject}/{run_accession}")
        == tmp_path / "2023" / "PRJNA123" / "ERR55"
    )
    with pytest.raises(ValueError, match="Unknown placeholder"):
        build_run_directory(tmp_path, record, "{not_a_real_field}")

    # Verify SraFastqConverter respects directory_template as well.
    def fake_run(command, **_kwargs):
        if command[0] == "prefetch":
            cache = Path(command[command.index("--output-directory") + 1])
            acc = command[1]
            (cache / acc).mkdir(parents=True, exist_ok=True)
            (cache / acc / f"{acc}.sra").write_bytes(b"sra")
        elif command[0] == "fasterq-dump":
            outdir = Path(command[command.index("--outdir") + 1])
            (outdir / "SRR55.fastq").write_bytes(b"@r1\nACGT\n+\n!!!!\n")
        elif command[0] == "gzip":
            src = Path(command[-1])
            Path(str(src) + ".gz").write_bytes(_gz_fastq())
            src.unlink()

    monkeypatch.setattr("pipeline.modules.sra_conversion.subprocess.run", fake_run)
    monkeypatch.setattr("pipeline.modules.sra_conversion.shutil.which", lambda _c: None)
    converter = SraFastqConverter(
        tmp_path / "out",
        temp_dir=tmp_path / "tmp",
        sra_cache_dir=tmp_path / "cache",
        directory_template="{organism}/{run_accession}",
    )
    res = converter.convert(
        {"run_accession": "SRR55", "library_layout": "SINGLE", "organism": "Vibrio cholerae"}
    )
    assert res["status"] == "downloaded"
    assert Path(res["paths"][0]).parent == tmp_path / "out" / "Vibrio_cholerae" / "SRR55" / "NCBI_SRA"


def test_weak_etag_resume_corrupt_stage_quarantine_and_stale_claim_recovery(
    monkeypatch, tmp_path
):
    payload = _gz_fastq()
    md5 = hashlib.md5(payload, usedforsecurity=False).hexdigest()
    database = RunDatabase(tmp_path / "runs.sqlite")
    manager = FastqDownloadManager(
        tmp_path / "out",
        database,
        retries=2,
        backoff_initial=0,
        backoff_max=0,
    )
    target = tmp_path / "out" / "weak.fastq.gz"
    stage = target.with_name(f"{target.stem}.download{target.suffix}.part")
    state_path = stage.with_name(stage.name + ".json")
    stage.parent.mkdir(parents=True, exist_ok=True)
    stage.write_bytes(payload[:10])
    state_path.write_text(
        json.dumps(
            {
                "url": "https://example.org/weak.fastq.gz",
                "expected_size": len(payload),
                "etag": 'W/"weak-v1"',
                "last_modified": "",
            }
        ),
        encoding="utf-8",
    )

    class ResumeResp:
        status_code = 206
        headers = {
            "Content-Range": f"bytes 10-{len(payload) - 1}/{len(payload)}",
            "Content-Length": str(len(payload) - 10),
            "ETag": 'W/"weak-v1"',
        }

        def __enter__(self):
            return self

        def __exit__(self, *_a):
            return None

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            yield payload[10:]

    monkeypatch.setattr("pipeline.modules.fastq_download.requests.get", lambda *_a, **_kw: ResumeResp())
    fetched = manager._fetch_file(
        "https://example.org/weak.fastq.gz", target, md5, len(payload)
    )
    assert fetched.read_bytes() == payload

    # Now test corrupt full-length staged file quarantine + stale claim recovery.
    payload2 = _gz_fastq(b"@read2\nGGGG\n+\n!!!!\n")
    md5_2 = hashlib.md5(payload2, usedforsecurity=False).hexdigest()
    target2 = tmp_path / "out" / "corrupt.fastq.gz"
    stage2 = target2.with_name(f"{target2.stem}.download{target2.suffix}.part")
    stage2.write_bytes(b"X" * len(payload2))
    # Insert a stale 'downloading' claim from a dead PID/token.
    url2 = "https://example.org/corrupt.fastq.gz"
    from pipeline.modules.fastq_download import _file_identity

    fkey2 = _file_identity(url2, md5_2)
    with sqlite3.connect(database.path) as conn:
        conn.execute(
            """INSERT INTO physical_files(file_key, source_url, expected_size, status, claim_token)
               VALUES (?, ?, ?, 'downloading', '999999:deadtoken')""",
            (fkey2, url2, len(payload2)),
        )

    class FullResp:
        def __init__(self, status, content, headers):
            self.status_code = status
            self._content = content
            self.headers = headers

        def __enter__(self):
            return self

        def __exit__(self, *_a):
            return None

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            yield self._content

    calls = []

    def fake_get2(_url, headers, **_kwargs):
        calls.append(dict(headers))
        if "Range" in headers:
            return FullResp(416, b"", {})
        return FullResp(200, payload2, {"Content-Length": str(len(payload2))})

    monkeypatch.setattr("pipeline.modules.fastq_download.requests.get", fake_get2)
    # The corrupt full-length stage is preserved as *.part-invalid, then the download is
    # retried automatically and the validated replacement is returned (stale claim reclaimed).
    reclaimed = manager._fetch_file(url2, target2, md5_2, len(payload2))
    assert reclaimed.read_bytes() == payload2
    assert list(target2.parent.glob("*.part-invalid*"))
    assert not stage2.exists()
    assert manager._invalid_log()[0]["reason"].startswith("Downloaded checksum mismatch")


def test_ncbi_fastq_files_urls_and_size_bytes_and_download_all_isolation(
    monkeypatch, tmp_path
):
    record = {
        "run_accession": "SRR99",
        "library_layout": "SINGLE",
        "ncbi_fastq_files": [
            {"url": "https://sra.example.org/SRR99.fastq.gz", "size": "1234", "md5": "abcd"}
        ],
    }
    urls, md5s, sizes = _fastq_sources(record)
    assert urls == [(0, "https://sra.example.org/SRR99.fastq.gz")]
    assert md5s == ["abcd"]
    assert sizes == ["1234"]
    assert pipeline_module._size_bytes(record) == 1234.0

    database = RunDatabase(tmp_path / "runs.sqlite")
    manager = FastqDownloadManager(tmp_path / "out", database, threads=2)

    def fake_download_run(rec):
        if rec["run_accession"] == "BAD":
            raise RuntimeError("boom")
        return {"run_accession": rec["run_accession"], "status": "downloaded", "paths": []}

    monkeypatch.setattr(manager, "download_run", fake_download_run)
    results = manager.download_all(
        [{"run_accession": "OK1"}, {"run_accession": "BAD"}, {"run_accession": "OK2"}]
    )
    assert [r["run_accession"] for r in results] == ["OK1", "BAD", "OK2"]
    assert results[0]["status"] == "downloaded"
    assert results[1]["status"] == "failed"
    assert "boom" in results[1]["error"]
    assert results[2]["status"] == "downloaded"


def test_cli_overrides_sources_filters_dates_and_direct_download(monkeypatch, tmp_path):
    cfg = _base_config(tmp_path)
    cfg["organism"]["all_organisms"] = True
    args = pipeline_module._parser().parse_args(
        [
            "search",
            "--organism",
            "Escherichia coli",
            "--sources",
            "ENA,NCBI",
            "--min-read-count",
            "100",
            "--max-read-count",
            "5000",
            "--max-file-size",
            "100000",
            "--organize-by",
            "organism",
        ]
    )
    pipeline_module._apply_cli_overrides(cfg, args)
    assert cfg["organism"]["all_organisms"] is False
    assert cfg["search"]["sources"] == ["ENA", "NCBI"]
    assert cfg["filters"]["min_read_count"] == 100
    assert cfg["filters"]["max_read_count"] == 5000
    assert cfg["filters"]["max_file_size"] == 100000
    assert cfg["output"]["directory_structure"] == "organism"

    # Combining --all-organisms with --organism raises.
    bad_args = pipeline_module._parser().parse_args(
        ["search", "--all-organisms", "--organism", "Escherichia coli"]
    )
    with pytest.raises(ValueError, match="cannot be combined"):
        pipeline_module._apply_cli_overrides(_base_config(tmp_path), bad_args)

    # INSDC date intervals and DD-Mon-YYYY normalize properly.
    assert pipeline_module._normalize_date("2020-01-01/2020-06-30", False) == "2020-01-01"
    assert pipeline_module._normalize_date("2020-01-01/2020-06-30", True) == "2020-06-30"
    assert pipeline_module._normalize_date("15-May-2020") == "2020-05-15"

    # `download` command without --search-id routes to run_pipeline when search criteria exist.
    cfg_file = tmp_path / "cfg.yaml"
    import yaml

    cfg_file.write_text(yaml.safe_dump(_base_config(tmp_path)), encoding="utf-8")
    called = []
    monkeypatch.setattr(
        pipeline_module,
        "run_pipeline",
        lambda config, parsed_args: called.append((parsed_args.command, parsed_args.download)) or 0,
    )
    rc = pipeline_module.main(["download", "--config", str(cfg_file), "--yes"])
    assert rc == 0
    assert called == [("download", True)]

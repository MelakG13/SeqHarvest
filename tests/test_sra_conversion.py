import gzip
import shutil
from pathlib import Path

import pytest

from pipeline.modules.database import RunDatabase
from pipeline.modules.fastq_download import FastqDownloadManager
from pipeline.modules.sra_conversion import SraFastqConverter


_FASTQ = b"@read1\nACGT\n+\n!!!!\n"


def _mock_sra_tools(monkeypatch, layout, mismatch=False):
    calls = []

    def fake_run(command, check, stdout, stderr, text):
        calls.append(command)
        if command[0] == "prefetch":
            output_index = command.index("--output-directory") + 1
            cache = Path(command[output_index])
            accession = command[1]
            sra_dir = cache / accession
            sra_dir.mkdir(parents=True, exist_ok=True)
            (sra_dir / f"{accession}.sra").write_bytes(b"fake sra")
        elif command[0] == "fasterq-dump":
            accession = Path(command[1]).stem
            output_dir = Path(command[command.index("--outdir") + 1])
            if "PAIR" in layout:
                (output_dir / f"{accession}_1.fastq").write_bytes(_FASTQ)
                second = _FASTQ + b"@read2\nACGT\n+\n!!!!\n" if mismatch else _FASTQ
                (output_dir / f"{accession}_2.fastq").write_bytes(second)
            else:
                (output_dir / f"{accession}.fastq").write_bytes(_FASTQ)
        elif command[0] == "gzip":
            source = Path(command[-1])
            with source.open("rb") as input_handle, gzip.open(
                str(source) + ".gz", "wb"
            ) as output_handle:
                shutil.copyfileobj(input_handle, output_handle)
            source.unlink()
        else:
            raise AssertionError(f"Unexpected command: {command}")

    monkeypatch.setattr("pipeline.modules.sra_conversion.subprocess.run", fake_run)
    monkeypatch.setattr("pipeline.modules.sra_conversion.shutil.which", lambda _cmd: None)
    return calls


@pytest.mark.parametrize(
    ("layout", "expected_files"),
    [("PAIRED", 2), ("SINGLE", 1)],
)
def test_sra_conversion_validates_and_compresses_layout(
    monkeypatch, tmp_path, layout, expected_files
):
    calls = _mock_sra_tools(monkeypatch, layout)
    converter = SraFastqConverter(
        tmp_path / "out",
        threads=2,
        temp_dir=tmp_path / "tmp",
        sra_cache_dir=tmp_path / "sra-cache",
    )

    result = converter.convert(
        {
            "run_accession": "SRR123",
            "library_layout": layout,
            "continent": "Africa",
            "country": "Kenya",
            "organism": "Example organism",
        }
    )

    assert result["status"] == "downloaded"
    assert len(result["paths"]) == expected_files
    assert len(result["checksums"]) == expected_files
    assert all(Path(path).suffix == ".gz" for path in result["paths"])
    assert (tmp_path / "out" / "logs" / "sra_conversion" / "SRR123.log").is_file()
    assert (tmp_path / "sra-cache" / "SRR123" / "SRR123.sra").is_file()
    assert not (tmp_path / "tmp" / "SRR123").exists()
    assert len(calls) == 2 + expected_files


def test_sra_conversion_failure_preserves_archive_and_working_files(monkeypatch, tmp_path):
    _mock_sra_tools(monkeypatch, "PAIRED", mismatch=True)
    converter = SraFastqConverter(
        tmp_path / "out",
        temp_dir=tmp_path / "tmp",
        sra_cache_dir=tmp_path / "sra-cache",
    )

    result = converter.convert(
        {"run_accession": "SRR124", "library_layout": "PAIRED"}
    )

    assert result["status"] == "failed"
    assert "different read counts" in result["error"]
    assert (tmp_path / "sra-cache" / "SRR124" / "SRR124.sra").is_file()
    assert (tmp_path / "tmp" / "SRR124" / "SRR124_1.fastq").is_file()
    assert not list((tmp_path / "out").rglob("SRR124_*.fastq.gz"))


def test_sra_fallback_is_persisted_and_does_not_convert_same_run_twice(
    monkeypatch, tmp_path
):
    calls = _mock_sra_tools(monkeypatch, "SINGLE")
    database = RunDatabase(tmp_path / "runs.sqlite")
    converter = SraFastqConverter(
        tmp_path / "out",
        temp_dir=tmp_path / "tmp",
        sra_cache_dir=tmp_path / "sra-cache",
    )
    manager = FastqDownloadManager(
        tmp_path / "out", database, sra_converter=converter
    )
    record = {"run_accession": "SRR125", "library_layout": "SINGLE"}

    first = manager.download_run(record)
    call_count = len(calls)
    second = manager.download_run(record)

    assert first["status"] == second["status"] == "downloaded"
    assert len(calls) == call_count
    assert database.get_download("SRR125")["checksums"] == first["checksums"]
    assert [event["status"] for event in database.get_status_history("SRR125")] == [
        "DOWNLOADING",
        "DOWNLOADED",
        "VALIDATED",
    ]

"""Convert public NCBI SRA runs to validated, compressed FASTQ files."""

from __future__ import annotations

import gzip
import logging
import os
import shutil
import subprocess
from pathlib import Path
from typing import Any

from . import resources
from .fastq_download import _md5, _validate_fastq, build_run_directory, resolve_directory_template


class SraFastqConverter:
    def __init__(
        self,
        output_dir: str | Path,
        threads: int = 4,
        temp_dir: str | Path | None = None,
        sra_cache_dir: str | Path | None = None,
        prefetch_command: str = "prefetch",
        fasterq_command: str = "fasterq-dump",
        pigz_command: str = "pigz",
        gzip_command: str = "gzip",
        retries: int = 2,
        directory_template: str | None = None,
        memory_mb: int | None = None,
    ) -> None:
        if threads < 1:
            raise ValueError("SRA conversion threads must be at least one")
        if retries < 1:
            raise ValueError("SRA conversion retries must be at least one")
        self.output_dir = Path(output_dir)
        self.threads = threads
        self.memory_mb = memory_mb          # fasterq-dump sorting memory per process (--mem); None = tool default
        self.temp_dir = Path(temp_dir) if temp_dir else self.output_dir / "tmp" / "sra"
        self.sra_cache_dir = (
            Path(sra_cache_dir)
            if sra_cache_dir
            else self.output_dir / "sra_cache"
        )
        self.prefetch_command = prefetch_command
        self.fasterq_command = fasterq_command
        self.pigz_command = pigz_command
        self.gzip_command = gzip_command
        self.retries = retries
        self.directory_template = directory_template
        resolve_directory_template(self.directory_template)

    def _memory_args(self) -> list[str]:
        """fasterq-dump sorts with `--mem` per thread; half of the per-process budget is spent on it (tool default 100MB)."""
        if not self.memory_mb:
            return []
        return ["--mem", f"{max(100, min(2048, (self.memory_mb // 2) // self.threads))}MB"]

    def _run(self, command: list[str], log_handle) -> None:
        for attempt in range(self.retries):
            try:
                subprocess.run(
                    command,
                    check=True,
                    stdout=log_handle,
                    stderr=subprocess.STDOUT,
                    text=True,
                )
                return
            except (OSError, subprocess.CalledProcessError):
                if attempt + 1 == self.retries:
                    raise
                log_handle.write(f"\nRetrying command after attempt {attempt + 1}.\n")
                log_handle.flush()

    def _run_directory(self, record: dict[str, Any]) -> Path:
        # Keep SRA-derived FASTQs separate from repository-provided ENA files.
        return (
            build_run_directory(self.output_dir, record, self.directory_template)
            / "NCBI_SRA"
        )

    def convert(self, record: dict[str, Any]) -> dict[str, Any]:
        """Convert one run; at most `download.max_processes` conversions run at the same time."""
        with resources.process_slot():
            return self._convert(record)

    def _convert(self, record: dict[str, Any]) -> dict[str, Any]:
        accession = str(record.get("run_accession", "")).strip()
        if not accession:
            return {"status": "failed", "error": "Missing run accession", "paths": []}

        layout = str(record.get("library_layout", "")).strip().upper()
        if "PAIR" in layout:
            suffixes = ("_1.fastq.gz", "_2.fastq.gz")
        elif "SINGLE" in layout or not layout:
            suffixes = (".fastq.gz",)
        else:
            return {
                "status": "failed",
                "error": f"Unsupported SRA library layout: {layout}",
                "paths": [],
            }

        run_dir = self._run_directory(record)
        run_dir.mkdir(parents=True, exist_ok=True)
        final_paths = [run_dir / f"{accession}{suffix}" for suffix in suffixes]
        try:
            if all(path.is_file() for path in final_paths):
                counts = [_validate_fastq(path) for path in final_paths]
                if len(counts) != 2 or counts[0] == counts[1]:
                    return {
                        "status": "downloaded",
                        "error": "",
                        "paths": [str(path) for path in final_paths],
                        "checksums": [_md5(path) for path in final_paths],
                        "conversion_log": "",
                        "conversion_source": "ncbi_sra",
                    }
        except (OSError, ValueError):
            pass

        cache_dir = self.sra_cache_dir / accession
        cache_dir.mkdir(parents=True, exist_ok=True)
        sra_path = cache_dir / f"{accession}.sra"
        work_dir = self.temp_dir / accession
        fasterq_temp = work_dir / "fasterq_tmp"
        work_dir.mkdir(parents=True, exist_ok=True)
        fasterq_temp.mkdir(parents=True, exist_ok=True)
        log_dir = self.output_dir / "logs" / "sra_conversion"
        log_dir.mkdir(parents=True, exist_ok=True)
        log_path = log_dir / f"{accession}.log"
        logger = logging.getLogger("WGSDataPipeline")

        try:
            with log_path.open("a", encoding="utf-8") as log_handle:
                log_handle.write(f"\n=== SRA conversion {accession} ===\n")
                if not sra_path.is_file() or sra_path.stat().st_size == 0:
                    self._run(
                        [
                            self.prefetch_command,
                            accession,
                            "--output-directory",
                            str(self.sra_cache_dir),
                        ],
                        log_handle,
                    )
                if not sra_path.is_file() or sra_path.stat().st_size == 0:
                    discovered = list(cache_dir.glob("*.sra"))
                    if len(discovered) == 1 and discovered[0].stat().st_size:
                        sra_path = discovered[0]
                    else:
                        raise FileNotFoundError(
                            f"prefetch did not create an SRA archive for {accession}"
                        )

                self._run(
                    [
                        self.fasterq_command,
                        str(sra_path),
                        "--split-files",
                        "--outdir",
                        str(work_dir),
                        "--temp",
                        str(fasterq_temp),
                        "--threads",
                        str(self.threads),
                        *self._memory_args(),
                    ],
                    log_handle,
                )

                plain_paths = (
                    [work_dir / f"{accession}_1.fastq", work_dir / f"{accession}_2.fastq"]
                    if len(suffixes) == 2
                    else [work_dir / f"{accession}.fastq"]
                )
                if not all(path.is_file() and path.stat().st_size for path in plain_paths):
                    raise FileNotFoundError(
                        f"fasterq-dump did not produce the expected "
                        f"{layout or 'single'}-end files for {accession}"
                    )
                read_counts = [_validate_fastq(path) for path in plain_paths]
                if len(read_counts) == 2 and read_counts[0] != read_counts[1]:
                    raise ValueError("Paired SRA FASTQ files have different read counts")

                compressor = shutil.which(self.pigz_command)
                compression_command = (
                    [compressor, "-f", "-p", str(self.threads)]
                    if compressor
                    else [self.gzip_command, "-f"]
                )
                compressed_paths: list[Path] = []
                for path in plain_paths:
                    self._run([*compression_command, str(path)], log_handle)
                    compressed = Path(str(path) + ".gz")
                    _validate_fastq(compressed)
                    compressed_paths.append(compressed)
                for staged, final in zip(compressed_paths, final_paths):
                    os.replace(staged, final)

            shutil.rmtree(work_dir)
            return {
                "status": "downloaded",
                "error": "",
                "paths": [str(path) for path in final_paths],
                "checksums": [_md5(path) for path in final_paths],
                "conversion_log": str(log_path),
                "conversion_source": "ncbi_sra",
                "sra_archive": str(sra_path),
            }
        except (OSError, subprocess.CalledProcessError, ValueError) as exc:
            logger.exception("SRA conversion failed for %s", accession)
            return {
                "status": "failed",
                "error": str(exc),
                "paths": [],
                "checksums": [],
                "conversion_log": str(log_path),
                "conversion_source": "ncbi_sra",
                "sra_archive": str(sra_path),
            }

"""Verified, resumable downloads of public ENA FASTQ files."""

from __future__ import annotations

import concurrent.futures
from datetime import datetime, timezone
import gzip
import hashlib
import logging
import json
import os
import sqlite3
import re
import shutil
import threading
import time
import zlib
from pathlib import Path
from urllib.parse import unquote, urlparse

import requests

from .database import RunDatabase
from .http_retry import HttpTrace, RetryPolicy, decide


class _DownloadProtocolError(ValueError):
    pass


class _ValidationFailure(ValueError):
    """A completed download failed checksum, size or FASTQ validation."""


def _unique_invalid_path(path: Path) -> Path:
    candidate = path.with_name(path.name + ".invalid")
    index = 1
    while candidate.exists() or candidate.with_name(candidate.name + ".json").exists():
        candidate = path.with_name(f"{path.name}.invalid.{index}")
        index += 1
    return candidate


def _safe_component(value: object, fallback: str) -> str:
    text = str(value or "").strip()
    text = re.sub(r"[^\w.-]+", "_", text, flags=re.UNICODE).strip("._")
    if text in {"", ".", ".."}:
        return fallback
    return text


DIRECTORY_PRESETS: dict[str, str] = {
    "default": "{continent}/{country}/{organism}/FASTQ",
    "continent_country_organism": "{continent}/{country}/{organism}/FASTQ",
    "flat": "FASTQ",
    "organism": "{organism}/FASTQ",
    "country": "{country}/{organism}/FASTQ",
    "platform": "{platform_family}/{library_layout}/{organism}/FASTQ",
    "bioproject": "{bioproject}/{biosample}/{run_accession}",
    "run": "{continent}/{country}/{organism}/FASTQ/{run_accession}",
}


def resolve_directory_template(directory_template: str | None) -> str:
    if not directory_template or not str(directory_template).strip():
        return DIRECTORY_PRESETS["default"]
    raw = str(directory_template).strip()
    return DIRECTORY_PRESETS.get(raw.lower(), raw)


def build_run_directory(
    output_dir: str | Path,
    record: dict,
    directory_template: str | None = None,
) -> Path:
    base = Path(output_dir)
    template = resolve_directory_template(directory_template)
    collection_date = str(record.get("collection_date", "")).strip()
    year_match = re.match(r"(\d{4})", collection_date)
    fields = {
        "continent": _safe_component(record.get("continent"), "Unknown_Continent"),
        "country": _safe_component(record.get("country"), "Unknown_Country"),
        "organism": _safe_component(record.get("organism"), "Unknown_Organism"),
        "platform": _safe_component(
            record.get("sequencing_platform") or record.get("instrument_platform"),
            "Unknown_Platform",
        ),
        "sequencing_platform": _safe_component(
            record.get("sequencing_platform") or record.get("instrument_platform"),
            "Unknown_Platform",
        ),
        "platform_family": _safe_component(
            record.get("platform_family") or record.get("sequencing_platform"),
            "Unknown_Platform",
        ),
        "sequencing_technology": _safe_component(
            record.get("sequencing_technology"), "Unknown_Technology"
        ),
        "read_type": _safe_component(
            record.get("read_type") or record.get("sequencing_technology"),
            "Unknown_ReadType",
        ),
        "bioproject": _safe_component(
            record.get("bioproject_accession"), "Unknown_BioProject"
        ),
        "bioproject_accession": _safe_component(
            record.get("bioproject_accession"), "Unknown_BioProject"
        ),
        "biosample": _safe_component(
            record.get("biosample_accession"), "Unknown_BioSample"
        ),
        "biosample_accession": _safe_component(
            record.get("biosample_accession"), "Unknown_BioSample"
        ),
        "run_accession": _safe_component(
            record.get("run_accession"), "Unknown_Run"
        ),
        "library_layout": _safe_component(
            record.get("library_layout"), "Unknown_Layout"
        ),
        "library_strategy": _safe_component(
            record.get("library_strategy"), "Unknown_Strategy"
        ),
        "year": year_match.group(1) if year_match else "Unknown_Year",
    }
    try:
        rendered = template.format(**fields)
    except KeyError as exc:
        raise ValueError(
            f"Unknown placeholder {exc} in directory template {template!r}. "
            f"Supported placeholders: {', '.join(sorted(fields))}"
        ) from exc
    parts = [
        _safe_component(part, "")
        for part in re.split(r"[\\/]+", rendered)
        if part and part.strip()
    ]
    if not parts or any(not part for part in parts):
        raise ValueError(f"Directory template {template!r} resolved to an invalid path")
    target = base.joinpath(*parts)
    resolved_base = base.resolve()
    resolved_target = target.resolve()
    if resolved_target != resolved_base and resolved_base not in resolved_target.parents:
        raise ValueError(f"Directory template {template!r} escapes output directory")
    return target


def _download_url(value: str) -> str:
    url = value.strip()
    if url.startswith("ftp://"):
        return "https://" + url[len("ftp://") :]
    if not url.startswith(("http://", "https://")):
        return "https://" + url
    return url


def _md5(path: Path) -> str:
    digest = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _content_range(value: str) -> tuple[int, int, int] | None:
    match = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", value.strip())
    if not match:
        return None
    return tuple(int(part) for part in match.groups())


def _file_identity(url: str, expected_md5: str) -> str:
    if expected_md5:
        identity = "md5:" + expected_md5.strip().lower()
    else:
        parsed = urlparse(_download_url(url))
        normalized = parsed._replace(
            scheme=parsed.scheme.lower(), netloc=parsed.netloc.lower(), fragment=""
        ).geturl()
        identity = "url:" + normalized
    return hashlib.sha256(identity.encode("utf-8")).hexdigest()


def _validate_fastq(path: Path) -> int:
    compressed = path.name.lower().endswith((".gz", ".gz.part"))
    opener = gzip.open if compressed else open
    record_lines: list[bytes] = []
    records = 0
    try:
        with opener(path, "rb") as handle:
            for line in handle:
                record_lines.append(line.rstrip(b"\r\n"))
                if len(record_lines) == 4:
                    header, sequence, plus, quality = record_lines
                    if not header.startswith(b"@"):
                        raise ValueError(f"FASTQ header invalid in {path.name}")
                    if not sequence:
                        raise ValueError(f"Empty FASTQ sequence in {path.name}")
                    if not plus.startswith(b"+"):
                        raise ValueError(f"FASTQ separator invalid in {path.name}")
                    if len(sequence) != len(quality):
                        raise ValueError(f"Sequence/quality length mismatch in {path.name}")
                    records += 1
                    record_lines.clear()
    except (OSError, EOFError, zlib.error) as exc:      # zlib.error: a flipped byte inside the compressed stream
        raise ValueError(f"FASTQ compression integrity check failed: {exc}") from exc
    if record_lines or not records:
        raise ValueError(f"Invalid FASTQ structure in {path.name}")
    return records


def _fastq_sources(record: dict) -> tuple[list[tuple[int, str]], list[str], list[str]]:
    raw_urls = str(record.get("fastq_ftp", "")).split(";")
    urls = [
        (index, _download_url(value))
        for index, value in enumerate(raw_urls)
        if value.strip() and value.strip().lower() not in {"nan", "none", "na", "n/a"}
    ]
    md5s = str(record.get("fastq_md5", "")).split(";")
    sizes = str(record.get("fastq_bytes", record.get("size_bytes", ""))).split(";")
    if not urls and isinstance(record.get("ncbi_fastq_files"), list):
        ncbi_urls: list[tuple[int, str]] = []
        ncbi_md5s: list[str] = []
        ncbi_sizes: list[str] = []
        for entry in record["ncbi_fastq_files"]:
            if not isinstance(entry, dict):
                continue
            raw_url = str(entry.get("url", "")).strip()
            if not raw_url:
                continue
            if not raw_url.lower().startswith(("http://", "https://", "ftp://")):
                continue
            idx = len(ncbi_urls)
            ncbi_urls.append((idx, _download_url(raw_url)))
            ncbi_md5s.append(str(entry.get("md5", "")).strip())
            ncbi_sizes.append(str(entry.get("size", entry.get("filesize", ""))).strip())
        if ncbi_urls:
            urls, md5s, sizes = ncbi_urls, ncbi_md5s, ncbi_sizes

    if "PAIR" not in str(record.get("library_layout", "")).upper() or len(urls) <= 2:
        return urls, md5s, sizes

    paired_urls = [
        item
        for item in urls
        if _paired_fastq_name(urlparse(item[1]).path) is not None
    ]
    if paired_urls:
        return paired_urls, md5s, sizes
    return urls, md5s, sizes


def _fastq_urls(record: dict) -> list[tuple[int, str]]:
    return _fastq_sources(record)[0]


def _paired_fastq_name(path: str) -> tuple[str, str] | None:
    match = re.search(
        r"^(?P<prefix>.+?)(?:_(?P<role>1|2|R1|R2))"
        r"(?:_(?P<chunk>\d{3}))?\.fastq(?:\.gz)?$",
        Path(path).name,
        re.IGNORECASE,
    )
    if not match:
        return None
    group = match.group("prefix").casefold()
    if match.group("chunk"):
        group += "_" + match.group("chunk")
    role = "R1" if match.group("role").upper() in {"1", "R1"} else "R2"
    return group, role


def _validated_read_counts(paths: list[Path], layout: str) -> list[int]:
    if not paths:
        raise ValueError("No FASTQ files were available for validation")
    counts = [_validate_fastq(path) for path in paths]
    normalized_layout = layout.upper()
    if "PAIR" in normalized_layout:
        groups: dict[str, dict[str, int]] = {}
        for path, read_count in zip(paths, counts):
            pair = _paired_fastq_name(path.name)
            if pair is None:
                raise ValueError(f"Unable to identify paired read role in {path.name}")
            group, role = pair
            if role in groups.setdefault(group, {}):
                raise ValueError(f"Duplicate {role} FASTQ for pair group {group}")
            groups[group][role] = read_count
        if not groups or any(set(pair) != {"R1", "R2"} for pair in groups.values()):
            raise ValueError("Paired-end run did not provide both files for every read group")
        if any(pair["R1"] != pair["R2"] for pair in groups.values()):
            raise ValueError("Paired FASTQ files have different read counts")
    elif "SINGLE" in normalized_layout and not paths:
        raise ValueError("Single-end run did not provide any FASTQ files")
    return counts


class FastqDownloadManager:
    def __init__(
        self,
        output_dir: str | Path,
        database: RunDatabase,
        threads: int = 4,
        retries: int = 5,
        sra_converter=None,
        connect_timeout: float = 30,
        read_timeout: float = 600,
        backoff_initial: float = 1,
        backoff_max: float = 30,
        directory_template: str | None = None,
        force_redownload: bool = False,
        skip_existing: bool = True,
        retry_policy: RetryPolicy | None = None,
    ) -> None:
        self.output_dir = Path(output_dir)
        self.database = database
        if int(threads) < 1:
            raise ValueError("Download threads must be at least one")
        if int(retries) < 1:
            raise ValueError("Download retries must be at least one")
        if connect_timeout <= 0 or read_timeout <= 0:
            raise ValueError("Download timeouts must be positive")
        if backoff_initial < 0 or backoff_max < backoff_initial:
            raise ValueError("Download backoff settings are invalid")
        self.threads = int(threads)
        self.retries = int(retries)
        self.sra_converter = sra_converter
        self.connect_timeout = float(connect_timeout)
        self.read_timeout = float(read_timeout)
        self.backoff_initial = float(backoff_initial)
        self.backoff_max = float(backoff_max)
        self.directory_template = directory_template
        self.force_redownload = bool(force_redownload)
        self.skip_existing = bool(skip_existing)
        resolve_directory_template(self.directory_template)
        self.policy = (retry_policy or RetryPolicy()).validate()
        self.policy.backoff_initial = self.backoff_initial
        self.policy.backoff_max = self.backoff_max
        self._local = threading.local()
        self._ok_hosts: set[str] = set()

    # -- per-run bookkeeping (thread-local: runs download in worker threads) --
    def _begin_run(self) -> None:
        self._local.trace = HttpTrace()
        self._local.invalid = []

    def _trace(self) -> HttpTrace:
        if not hasattr(self._local, "trace"):
            self._begin_run()
        return self._local.trace

    def _invalid_log(self) -> list:
        if not hasattr(self._local, "invalid"):
            self._begin_run()
        return self._local.invalid

    def _quarantine(self, path: Path, reason: str) -> Path | None:
        """Move an invalid file aside (never overwrite, never delete).

        The original validation failure is written next to it as
        ``<name>.invalid.json`` and kept in the per-run log, which ends up in
        the download result.
        """
        logger = logging.getLogger("WGSDataPipeline")
        if not path.exists():
            return None
        destination = _unique_invalid_path(path)
        size = path.stat().st_size
        os.replace(path, destination)
        info = {
            "file": path.name,
            "quarantined_as": destination.name,
            "reason": reason,
            "size": size,
            "time": datetime.now(timezone.utc).isoformat(),
        }
        try:
            destination.with_name(destination.name + ".json").write_text(
                json.dumps(info, indent=2), encoding="utf-8"
            )
        except OSError:
            pass
        self._invalid_log().append(info)
        logger.warning(
            "Invalid file %s preserved as %s (%s); re-downloading.",
            path.name, destination.name, reason,
        )
        return destination

    @property
    def _effective_force(self) -> bool:
        return self.force_redownload or not self.skip_existing

    def _run_directory(self, record: dict) -> Path:
        return build_run_directory(self.output_dir, record, self.directory_template)

    def _register_sra_files(
        self, accession: str, paths: list[Path], layout: str
    ) -> list[str]:
        _validated_read_counts(paths, layout)
        checksums = [_md5(path) for path in paths]
        for path, checksum in zip(paths, checksums):
            file_key = hashlib.sha256(
                f"md5:{checksum}".encode("utf-8")
            ).hexdigest()
            self.database.register_physical_file(
                file_key,
                f"ncbi-sra://{accession}/{path.name}",
                str(path),
                checksum,
                path.stat().st_size,
            )
            self.database.link_run_file(accession, file_key, path.name)
        return checksums

    def _fetch_file(
        self,
        url: str,
        target: Path,
        expected_md5: str,
        expected_size: int | None,
    ) -> Path:
        file_key = _file_identity(url, expected_md5)
        deadline = time.monotonic() + 600
        while True:
            claim = self.database.claim_physical_file(
                file_key, url, expected_size=expected_size
            )
            claim_token = claim.get("claim_token")
            if claim["action"] == "wait":
                if time.monotonic() >= deadline:
                    raise TimeoutError(f"Timed out waiting for shared FASTQ file {target.name}")
                time.sleep(0.25)
                continue
            if claim["action"] == "reuse" and not self._effective_force:
                existing = Path(claim["path"])
                try:
                    if expected_size is not None and existing.stat().st_size != expected_size:
                        raise ValueError(f"Existing file size mismatch for {existing.name}")
                    if expected_md5 and _md5(existing).lower() != expected_md5.lower():
                        raise ValueError(f"Existing file checksum mismatch for {existing.name}")
                    _validate_fastq(existing)
                except (OSError, ValueError) as exc:
                    self._quarantine(existing, str(exc))
                    self.database.finish_physical_file(file_key, "failed")
                    continue
                return existing
            if claim["action"] == "reuse" and self._effective_force:
                self.database.finish_physical_file(file_key, "failed")
                continue
            try:
                downloaded = self._fetch_file_content(
                    url, target, expected_md5, expected_size
                )
            except Exception:
                self.database.finish_physical_file(
                    file_key, "failed", claim_token=claim_token
                )
                raise
            self.database.finish_physical_file(
                file_key,
                "downloaded",
                path=str(downloaded),
                checksum=_md5(downloaded),
                expected_size=downloaded.stat().st_size,
                claim_token=claim_token,
            )
            return downloaded

    def _fetch_file_content(
        self,
        url: str,
        target: Path,
        expected_md5: str,
        expected_size: int | None,
    ) -> Path:
        """Return a validated copy of ``target``, repairing invalid files.

        An existing finished file that fails size, checksum or FASTQ checks is
        preserved with an ``.invalid`` suffix (plus a ``.json`` note holding the
        failure) and replaced by a fresh download.  A fresh download that fails
        validation is quarantined the same way and retried up to
        ``max_verification_retries`` times.  A replacement is only returned once
        it has passed every check.
        """
        target.parent.mkdir(parents=True, exist_ok=True)
        logger = logging.getLogger("WGSDataPipeline")
        if not self._effective_force and target.exists():
            if target.stat().st_size == 0:
                logger.warning(
                    "Existing target %s is empty (0 bytes); staging fresh download.",
                    target.name,
                )
                self._quarantine(target, "empty (0 bytes) file")
            else:
                try:
                    if expected_size is not None and target.stat().st_size != expected_size:
                        raise _ValidationFailure(
                            f"Existing file size mismatch for {target.name}: "
                            f"{target.stat().st_size} != {expected_size} (truncated or wrong file)"
                        )
                    if expected_md5 and _md5(target).lower() != expected_md5.lower():
                        raise _ValidationFailure(
                            f"Existing file checksum mismatch for {target.name}"
                        )
                    _validate_fastq(target)
                    return target
                except ValueError as exc:
                    self._quarantine(target, str(exc))

        last: Exception | None = None
        for round_ in range(self.policy.verification_retries + 1):
            try:
                return self._download_once(url, target, expected_md5, expected_size)
            except _ValidationFailure as exc:
                last = exc
                logger.warning(
                    "Downloaded copy of %s failed validation (round %d/%d): %s",
                    target.name, round_ + 1, self.policy.verification_retries + 1, exc,
                )
        assert last is not None
        raise last

    def _download_once(
        self,
        url: str,
        target: Path,
        expected_md5: str,
        expected_size: int | None,
    ) -> Path:
        logger = logging.getLogger("WGSDataPipeline")
        partial = target.with_name(target.name + ".part")
        stage = target.with_name(
            f"{target.stem}.download{target.suffix}.part"
        )
        state_path = stage.with_name(stage.name + ".json")
        restart_stage = target.with_name(
            f"{target.stem}.restart{target.suffix}.part"
        )
        restart_state_path = restart_stage.with_name(restart_stage.name + ".json")
        timeout = (self.connect_timeout, self.read_timeout)

        if not stage.exists() and restart_stage.is_file() and restart_stage.stat().st_size:
            restart_state = self._read_partial_state(restart_state_path, url, expected_size)
            if restart_state or restart_state_path.exists():
                os.replace(restart_stage, stage)
                if restart_state_path.exists():
                    os.replace(restart_state_path, state_path)

        if not stage.exists() and partial.is_file() and partial.stat().st_size:
            try:
                state = self._verify_remote_prefix(url, partial, expected_size)
            except requests.RequestException as exc:
                logger.warning(
                    "Could not verify preserved partial %s (%s: %s); "
                    "it will be retained and a separate transfer started.",
                    partial.name,
                    type(exc).__name__,
                    exc,
                )
                state = None
            if state is not None:
                shutil.copyfile(partial, stage)
                self._write_partial_state(state_path, url, expected_size, state)

        trace = self._trace()
        counters: dict[str, int] = {}
        host = urlparse(url).netloc.lower()
        attempt = -1
        while True:
            attempt += 1
            start = stage.stat().st_size if stage.exists() else 0
            state = self._read_partial_state(state_path, url, expected_size)
            force_restart = False
            headers = {"Accept-Encoding": "identity"}
            if start:
                headers["Range"] = f"bytes={start}-"
                validator = state.get("etag") or state.get("last_modified")
                if validator:
                    headers["If-Range"] = validator
            attempt_started = time.monotonic()
            http_error: dict | None = None
            try:
                logger.info(
                    "Download attempt %d/%d for %s (offset=%d, timeout=%ss connect/%ss read)",
                    attempt + 1,
                    self.retries,
                    target.name,
                    start,
                    self.connect_timeout,
                    self.read_timeout,
                )
                with requests.get(
                    url,
                    headers=headers,
                    stream=True,
                    timeout=timeout,
                ) as response:
                    if response.status_code == 416 and start:
                        if expected_size is not None and start == expected_size:
                            break
                        raise _DownloadProtocolError(
                            f"Server rejected resume offset {start} for {target.name}"
                        )
                    if response.status_code >= 400:
                        http_error = {
                            "status": response.status_code,
                            "headers": dict(getattr(response, "headers", {}) or {}),
                            "body": self._error_body(response),
                        }
                    response.raise_for_status()
                    trace.last_status = response.status_code
                    self._ok_hosts.add(host)
                    response_headers = getattr(response, "headers", {})
                    append = False
                    total_size = expected_size
                    if response.status_code == 206:
                        content_range = _content_range(
                            response_headers.get("Content-Range", "")
                        )
                        if content_range is None:
                            raise _DownloadProtocolError(
                                f"Invalid Content-Range for {target.name}"
                            )
                        range_start, range_end, range_total = content_range
                        if range_start != start:
                            raise _DownloadProtocolError(
                                f"Server returned byte range starting at {range_start}; "
                                f"requested {start} for {target.name}"
                            )
                        if range_end < range_start:
                            raise _DownloadProtocolError(
                                f"Server returned an empty byte range for {target.name}"
                            )
                        if expected_size is not None and range_total != expected_size:
                            raise _DownloadProtocolError(
                                f"Server file size changed for {target.name}: "
                                f"{range_total} != {expected_size}"
                            )
                        if start and headers.get("If-Range"):
                            if_range = headers["If-Range"]
                            is_etag = if_range.startswith('"') or if_range.casefold().startswith('w/"')
                            validator_name = "ETag" if is_etag else "Last-Modified"
                            response_validator = response_headers.get(
                                validator_name, ""
                            )
                            if (
                                response_validator
                                and response_validator != if_range
                            ):
                                raise _DownloadProtocolError(
                                    f"Remote validator changed while resuming {target.name}"
                                )
                        total_size = range_total
                        append = start > 0
                        declared_length = response_headers.get("Content-Length")
                        if (
                            declared_length is not None
                            and int(declared_length) != range_end - range_start + 1
                        ):
                            raise _DownloadProtocolError(
                                f"Content-Length disagrees with Content-Range for {target.name}"
                            )
                    elif start and response.status_code == 200:
                        logger.warning(
                            "Server ignored Range for %s; restarting in a separate staging file.",
                            target.name,
                        )
                    elif response.status_code != 200:
                        raise _DownloadProtocolError(
                            f"Unexpected HTTP status {response.status_code} for {target.name}"
                        )

                    declared_length = response_headers.get("Content-Length")
                    if declared_length is not None:
                        declared_length_value = int(declared_length)
                        if not append and expected_size is not None and (
                            declared_length_value != expected_size
                        ):
                            raise _DownloadProtocolError(
                                f"Content-Length mismatch for {target.name}: "
                                f"{declared_length_value} != {expected_size}"
                            )
                    else:
                        declared_length_value = None

                    response_validator = {
                        "etag": response_headers.get("ETag", ""),
                        "last_modified": response_headers.get("Last-Modified", ""),
                    }
                    self._write_partial_state(
                        state_path, url, expected_size, response_validator
                    )
                    written = 0
                    mode = "ab" if append else "wb"
                    with stage.open(mode) as handle:
                        for chunk in response.iter_content(chunk_size=1024 * 1024):
                            if chunk:
                                handle.write(chunk)
                                written += len(chunk)
                        handle.flush()
                        os.fsync(handle.fileno())
                    elapsed = time.monotonic() - attempt_started
                    if (
                        declared_length_value is not None
                        and written != declared_length_value
                    ):
                        raise requests.ConnectionError(
                            f"Response ended after {written} bytes; "
                            f"Content-Length declared {declared_length_value}"
                        )
                    if total_size is not None and stage.stat().st_size > total_size:
                        raise _DownloadProtocolError(
                            f"Staging file exceeds expected size for {target.name}"
                        )
                    if total_size is not None and stage.stat().st_size < total_size:
                        raise requests.ConnectionError(
                            f"Response ended at {stage.stat().st_size} of "
                            f"{total_size} bytes for {target.name}"
                        )
                    logger.info(
                        "Received %d bytes for %s in %.1f seconds (HTTP %d).",
                        written,
                        target.name,
                        elapsed,
                        response.status_code,
                    )
                break
            except (requests.RequestException, _DownloadProtocolError) as exc:
                if isinstance(exc, _DownloadProtocolError):
                    force_restart = True
                status = None
                if isinstance(exc, requests.HTTPError):
                    if http_error is not None:
                        status = http_error["status"]
                    elif exc.response is not None:
                        status = exc.response.status_code
                if status is not None:
                    trace.last_status = status
                headers_seen = (http_error or {}).get("headers") or (
                    dict(exc.response.headers)
                    if isinstance(exc, requests.HTTPError) and exc.response is not None
                    else {}
                )
                body_seen = (http_error or {}).get("body", "")
                if status is not None:
                    decision = decide(
                        status, headers_seen, body_seen, attempt, counters,
                        self.policy, host_succeeded=host in self._ok_hosts,
                    )
                else:
                    decision = decide(None, {}, "", attempt, counters, self.policy)
                generic_failures = counters.get("generic", 0)
                if decision.kind in {"network", "server_error"}:
                    counters["generic"] = generic_failures + 1
                    if counters["generic"] >= self.retries:
                        decision.retry = False
                        decision.reason += f"; {self.retries} attempts exhausted"
                trace.add(
                    file=target.name, attempt=attempt + 1, status=status,
                    error=f"{type(exc).__name__}: {exc}"[:300],
                    decision="retry" if decision.retry else "stop",
                    kind=decision.kind, reason=decision.reason,
                    delay=round(decision.delay, 2),
                )
                if not decision.retry:
                    trace.outcome = (
                        f"failed: {decision.reason}" if status else f"failed: {type(exc).__name__}"
                    )
                    if isinstance(exc, requests.HTTPError) and decision.kind == "permanent":
                        raise requests.HTTPError(
                            f"{decision.reason} for {target.name} ({url})",
                            response=exc.response,
                        ) from exc
                    raise
                trace.retries += 1
                elapsed = time.monotonic() - attempt_started
                current_size = stage.stat().st_size if stage.exists() else 0
                logger.warning(
                    "Download attempt %d failed for %s after %.1f seconds "
                    "(staged=%d bytes): %s; retrying in %.1fs (%s)",
                    attempt + 1,
                    target.name,
                    elapsed,
                    current_size,
                    f"{type(exc).__name__}: {exc}",
                    decision.delay,
                    decision.reason,
                )
                if decision.delay:
                    time.sleep(decision.delay)
                if force_restart:
                    if stage.exists():
                        stage.replace(
                            stage.with_name(
                                f"{stage.name}.unverified-{attempt + 1}"
                            )
                        )
                    state_path.unlink(missing_ok=True)
                    stage = target.with_name(
                        f"{target.stem}.restart{target.suffix}.part"
                    )
                    state_path = stage.with_name(stage.name + ".json")

        if not stage.exists() or stage.stat().st_size == 0:
            raise ValueError(f"Download produced no data for {target.name}")
        try:
            if expected_size is not None and stage.stat().st_size != expected_size:
                raise ValueError(
                    f"Downloaded size mismatch for {target.name}: "
                    f"{stage.stat().st_size} != {expected_size}"
                )
            if expected_md5 and _md5(stage).lower() != expected_md5.lower():
                raise ValueError(f"Downloaded checksum mismatch for {target.name}")
            read_count = _validate_fastq(stage)
        except ValueError as exc:
            # keep the bad transfer for inspection, never delete it
            moved = self._quarantine_stage(stage, target, str(exc))
            state_path.unlink(missing_ok=True)
            self._trace().add(file=target.name, kind="validation", reason=str(exc),
                              quarantined_as=moved.name if moved else "")
            raise _ValidationFailure(str(exc)) from exc
        os.replace(stage, target)
        try:
            state_path.unlink()
        except FileNotFoundError:
            pass
        if partial.is_file():
            logger.info(
                "Retained original partial file %s after finalizing validated download.",
                partial.name,
            )
        logger.info(
            "Validated %s: %d FASTQ reads, %d bytes.",
            target.name,
            read_count,
            target.stat().st_size,
        )
        return target

    def _quarantine_stage(self, stage: Path, target: Path, reason: str) -> Path | None:
        if not stage.exists():
            return None
        holder = target.with_name(target.name + ".part-invalid")
        destination = _unique_invalid_path(holder)
        os.replace(stage, destination)
        info = {"file": target.name, "quarantined_as": destination.name,
                "reason": reason, "size": destination.stat().st_size,
                "time": datetime.now(timezone.utc).isoformat(), "stage": True}
        try:
            destination.with_name(destination.name + ".json").write_text(
                json.dumps(info, indent=2), encoding="utf-8")
        except OSError:
            pass
        self._invalid_log().append(info)
        return destination

    @staticmethod
    def _error_body(response) -> str:
        try:
            raw = response.content[:2048]
            return raw.decode("utf-8", "replace") if isinstance(raw, bytes) else str(raw)
        except Exception:
            try:
                return str(response.text)[:2048]
            except Exception:
                return ""

    def _verify_remote_prefix(
        self, url: str, path: Path, expected_size: int | None
    ) -> dict[str, str] | None:
        prefix_size = path.stat().st_size
        if expected_size is not None and prefix_size > expected_size:
            return None
        headers = {
            "Accept-Encoding": "identity",
            "Range": f"bytes=0-{prefix_size - 1}",
        }
        with requests.get(
            url,
            headers=headers,
            stream=True,
            timeout=(self.connect_timeout, self.read_timeout),
        ) as response:
            if response.status_code != 206:
                return None
            response_headers = getattr(response, "headers", {})
            content_range = _content_range(
                response_headers.get("Content-Range", "")
            )
            if content_range is None:
                return None
            range_start, range_end, range_total = content_range
            if (
                range_start != 0
                or range_end != prefix_size - 1
                or (expected_size is not None and range_total != expected_size)
            ):
                return None
            content_length = response_headers.get("Content-Length")
            if content_length is not None and int(content_length) != prefix_size:
                return None
            matched = True
            received = 0
            with path.open("rb") as local:
                for chunk in response.iter_content(chunk_size=1024 * 1024):
                    if chunk:
                        received += len(chunk)
                        if local.read(len(chunk)) != chunk:
                            matched = False
            if received != prefix_size or not matched:
                return None
            return {
                "etag": response_headers.get("ETag", ""),
                "last_modified": response_headers.get("Last-Modified", ""),
            }

    @staticmethod
    def _read_partial_state(
        state_path: Path, url: str, expected_size: int | None
    ) -> dict[str, str]:
        try:
            state = json.loads(state_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            return {}
        if (
            state.get("url") != url
            or state.get("expected_size") != expected_size
        ):
            return {}
        return {
            "etag": str(state.get("etag", "")),
            "last_modified": str(state.get("last_modified", "")),
        }

    @staticmethod
    def _write_partial_state(
        state_path: Path,
        url: str,
        expected_size: int | None,
        validators: dict[str, str],
    ) -> None:
        temporary = state_path.with_name(state_path.name + ".tmp")
        temporary.write_text(
            json.dumps(
                {
                    "url": url,
                    "expected_size": expected_size,
                    "etag": validators.get("etag", ""),
                    "last_modified": validators.get("last_modified", ""),
                }
            ),
            encoding="utf-8",
        )
        os.replace(temporary, state_path)

    def download_run(self, record: dict) -> dict:
        accession = str(record.get("run_accession", "")).strip()
        if not accession:
            return {"run_accession": "", "status": "failed", "error": "Missing run accession"}

        self._begin_run()
        previous = self.database.get_download(accession)
        if previous and previous["status"] == "downloaded" and not self._effective_force:
            paths = [Path(path) for path in previous["paths"]]
            if paths and all(path.is_file() and path.stat().st_size > 0 for path in paths):
                try:
                    _validated_read_counts(
                        paths, str(record.get("library_layout", ""))
                    )
                    checksums = [_md5(path) for path in paths]
                    if previous["checksums"] and checksums != previous["checksums"]:
                        raise ValueError("Previously downloaded file checksum changed")
                    return {
                        "run_accession": accession,
                        "status": "downloaded",
                        "error": "",
                        "paths": [str(path) for path in paths],
                        "checksums": checksums,
                        "download_date": previous["download_date"],
                        "download_source": previous.get("source") or "EXISTING",
                        "reused": True,
                    }
                except (OSError, ValueError) as exc:
                    logging.getLogger("WGSDataPipeline").warning(
                        "Previously downloaded files for %s failed validation: %s; "
                        "invalid files will be preserved and re-downloaded.",
                        accession,
                        exc,
                    )
                    self._invalid_log().append({
                        "file": ", ".join(path.name for path in paths),
                        "reason": str(exc), "stage": "previous_download_check",
                        "time": datetime.now(timezone.utc).isoformat(),
                    })
            else:
                logging.getLogger("WGSDataPipeline").warning(
                    "Previously downloaded file(s) for %s are missing or empty; retrying.",
                    accession,
                )

        indexed_links, md5s, sizes = _fastq_sources(record)
        links = [url for _, url in indexed_links]
        self.database.set_download(
            accession,
            "downloading",
            previous["paths"] if previous else [],
            "",
            previous["checksums"] if previous else [],
            source="ENA" if links else "NCBI_SRA",
        )
        self.database.record_statuses(
            [(accession, "DOWNLOADING", {"source": "ENA" if links else "NCBI_SRA"})]
        )
        if not links:
            if self.sra_converter is not None:
                conversion = self.sra_converter.convert(record)
                converted_paths = [
                    Path(path) for path in conversion.get("paths", [])
                ]
                status = conversion["status"]
                error = conversion.get("error", "")
                checksums: list[str] = []
                if status == "downloaded":
                    try:
                        checksums = self._register_sra_files(
                            accession,
                            converted_paths,
                            str(record.get("library_layout", "")),
                        )
                    except (OSError, ValueError) as exc:
                        status = "failed"
                        error = f"SRA FASTQ validation failed: {exc}"
                result = {
                    "run_accession": accession,
                    "status": status,
                    "error": error,
                    "paths": [str(path) for path in converted_paths]
                    if status == "downloaded"
                    else [],
                    "checksums": checksums
                    if status == "downloaded"
                    else [],
                    "download_date": datetime.now(timezone.utc).isoformat(),
                    "download_source": conversion.get("conversion_source", "ncbi_sra"),
                    "conversion_log": conversion.get("conversion_log", ""),
                    "sra_archive": conversion.get("sra_archive", ""),
                }
                self.database.set_download(
                    accession,
                    result["status"],
                    result["paths"],
                    result["error"],
                    result["checksums"],
                    source=result["download_source"],
                )
                self.database.record_statuses(
                    [
                        (
                            accession,
                            "DOWNLOADED" if status == "downloaded" else "FAILED",
                            {"error": result["error"], "source": result["download_source"]},
                        )
                    ]
                    + (
                        [(accession, "VALIDATED", {"paths": result["paths"]})]
                        if status == "downloaded"
                        else []
                    )
                )
                return result
            result = {
                "run_accession": accession,
                "status": "unavailable",
                "error": "No public FASTQ download links are available",
                "paths": [],
                "download_date": datetime.now(timezone.utc).isoformat(),
            }
            self.database.set_download(
                accession, result["status"], error=result["error"]
            )
            self.database.record_statuses(
                [
                    (
                        accession,
                        "FAILED",
                        {"error": result["error"], "download_status": "unavailable"},
                    )
                ]
            )
            return result

        run_dir = self._run_directory(record)
        downloaded: list[Path] = []
        reused_all = True
        error = ""
        try:
            for index, (metadata_index, url) in enumerate(indexed_links):
                name = unquote(Path(urlparse(url).path).name)
                if not name or Path(name).name != name:
                    raise ValueError(f"Unsafe FASTQ filename in URL: {url}")
                md5 = (
                    md5s[metadata_index].strip()
                    if metadata_index < len(md5s)
                    else ""
                )
                if md5.lower() in {"nan", "none"}:
                    md5 = ""
                size_text = (
                    sizes[metadata_index].strip()
                    if metadata_index < len(sizes)
                    else ""
                )
                expected_size = int(size_text) if size_text.isdigit() else None
                target_path = run_dir / name
                existed_valid_before = (
                    not self._effective_force
                    and target_path.is_file()
                    and target_path.stat().st_size > 0
                )
                invalid_before = len(self._invalid_log())
                fetched = self._fetch_file(url, target_path, md5, expected_size)
                if not existed_valid_before or len(self._invalid_log()) > invalid_before:
                    reused_all = False
                downloaded.append(fetched)
                file_role = (
                    _paired_fastq_name(name)[1]
                    if _paired_fastq_name(name)
                    else f"FILE{index + 1}"
                )
                self.database.link_run_file(
                    accession, _file_identity(url, md5), file_role
                )

            _validated_read_counts(
                downloaded, str(record.get("library_layout", ""))
            )
        except (OSError, ValueError, requests.RequestException) as exc:
            error = str(exc)
            if self.sra_converter is not None:
                conversion = self.sra_converter.convert(record)
                if conversion["status"] == "downloaded":
                    downloaded = [Path(path) for path in conversion["paths"]]
                    try:
                        checksums = self._register_sra_files(
                            accession,
                            downloaded,
                            str(record.get("library_layout", "")),
                        )
                        status = "downloaded"
                        error = ""
                        source = "ncbi_sra"
                        conversion_log = conversion.get("conversion_log", "")
                        sra_archive = conversion.get("sra_archive", "")
                    except (OSError, ValueError) as validation_error:
                        status = "failed"
                        error = f"SRA FASTQ validation failed: {validation_error}"
                        source = "ncbi_sra"
                        conversion_log = conversion.get("conversion_log", "")
                        sra_archive = conversion.get("sra_archive", "")
                        downloaded = []
                else:
                    status = "failed"
                    error = (
                        f"ENA FASTQ retrieval failed: {exc}; "
                        f"NCBI SRA conversion failed: {conversion.get('error', '')}"
                    )
                    source = "ENA"
                    conversion_log = conversion.get("conversion_log", "")
                    sra_archive = conversion.get("sra_archive", "")
            else:
                status = "failed"
                source = "ENA"
                conversion_log = ""
                sra_archive = ""
        else:
            status = "downloaded"
            source = "ENA"
            conversion_log = ""
            sra_archive = ""

        result = {
            "run_accession": accession,
            "status": status,
            "error": error,
            "paths": [str(path) for path in downloaded],
            "checksums": [_md5(path) for path in downloaded if path.exists()],
            "download_date": datetime.now(timezone.utc).isoformat(),
            "download_source": source,
            "conversion_log": conversion_log,
            "sra_archive": sra_archive,
            "reused": bool(status == "downloaded" and source == "ENA" and reused_all),
        }
        trace = self._trace()
        if status == "downloaded" and not trace.outcome:
            trace.outcome = "success" if trace.retries == 0 else f"success after {trace.retries} retries"
        elif status != "downloaded" and not trace.outcome and error:
            trace.outcome = f"failed: {error[:200]}"
        invalid = list(self._invalid_log())
        if trace.events or trace.last_status is not None:
            result["http"] = trace.summary()
        if invalid:
            result["invalid_files"] = invalid
            result["recovered_from_invalid"] = bool(status == "downloaded")
        self.database.set_download(
            accession, status, result["paths"], error, result["checksums"],
            source=source,
        )
        self.database.record_statuses(
            [(accession, "DOWNLOADED" if status == "downloaded" else "FAILED",
              {"error": error, **({"http": result["http"]} if "http" in result else {}),
               **({"invalid_files": invalid} if invalid else {})})]
            + (
                [(accession, "VALIDATED", {"paths": result["paths"]})]
                if status == "downloaded"
                else []
            )
        )
        return result

    def download_all(self, records: list[dict]) -> list[dict]:
        if not records:
            return []
        ordered_results: list[dict | None] = [None] * len(records)
        with concurrent.futures.ThreadPoolExecutor(max_workers=self.threads) as executor:
            future_to_idx = {
                executor.submit(self.download_run, record): idx
                for idx, record in enumerate(records)
            }
            for future in concurrent.futures.as_completed(future_to_idx):
                idx = future_to_idx[future]
                accession = str(records[idx].get("run_accession", "")).strip()
                try:
                    ordered_results[idx] = future.result()
                except Exception as exc:
                    logging.getLogger("WGSDataPipeline").exception(
                        "Unexpected error downloading %s", accession
                    )
                    error_msg = f"{type(exc).__name__}: {exc}"
                    if accession:
                        # Recording the failure must never end the whole run: if the status database is busy,
                        # the run is still returned as failed (and is retried next time it is started).
                        try:
                            self.database.set_download(accession, "failed", [], error_msg, [])
                            self.database.record_statuses(
                                [(accession, "FAILED", {"error": error_msg})]
                            )
                        except sqlite3.Error as db_exc:
                            logging.getLogger("WGSDataPipeline").error(
                                "Could not record the failure of %s in the status database (%s); "
                                "the run is reported as failed and will be retried on the next start.",
                                accession, db_exc,
                            )
                    ordered_results[idx] = {
                        "run_accession": accession,
                        "status": "failed",
                        "error": error_msg,
                        "paths": [],
                        "checksums": [],
                        "download_date": datetime.now(timezone.utc).isoformat(),
                        "download_source": "",
                        "reused": False,
                    }
        return [res for res in ordered_results if res is not None]


def validate_downloaded_runs(
    records: list[dict],
    database: RunDatabase | None = None,
) -> list[dict]:
    """Validate downloaded FASTQ files for each record against disk, size, MD5, and structure."""
    downloads_by_acc = (
        database.get_downloads(
            [str(r.get("run_accession", "")) for r in records if r.get("run_accession")]
        )
        if database is not None
        else {}
    )
    results: list[dict] = []
    for record in records:
        accession = str(record.get("run_accession", "")).strip()
        dl = downloads_by_acc.get(accession)
        raw_paths = (
            dl["paths"]
            if dl and dl.get("paths")
            else record.get("download_paths") or []
        )
        paths = [Path(p) for p in raw_paths if str(p).strip()]

        download_source = (
            str((dl or {}).get("source") or record.get("download_source") or "")
            .strip()
            .upper()
        )
        if not download_source and database is not None and accession:
            try:
                physical_sources = [
                    str(item.get("source_url") or "").lower()
                    for item in database.get_run_files(accession)
                ]
                if any(source.startswith("ncbi-sra://") for source in physical_sources):
                    download_source = "NCBI_SRA"
                elif any(physical_sources):
                    download_source = "ENA"
            except (AttributeError, OSError):
                pass

        is_sra_download = "SRA" in download_source
        if not paths:
            status = dl["status"] if dl else record.get("download_status", "not_attempted")
            v_status = (
                "unavailable"
                if status == "unavailable"
                else "incomplete_transfer"
                if status == "downloading"
                else "failed"
                if status == "failed"
                else "not_downloaded"
            )
            results.append(
                {
                    "run_accession": accession,
                    "validation_status": v_status,
                    "valid": False,
                    "files_checked": 0,
                    "read_counts": [],
                    "paths": [],
                    "error": (dl.get("error", "") if dl else "") or "No downloaded files recorded",
                }
            )
            continue

        missing = [str(p) for p in paths if not p.is_file()]
        if missing:
            error_msg = f"Missing file(s): {', '.join(missing)}"
            if database is not None and accession:
                database.set_download(accession, "failed", [str(p) for p in paths], error_msg, dl["checksums"] if dl else [])
                database.record_statuses([(accession, "FAILED", {"error": error_msg, "validation": True})])
            results.append(
                {
                    "run_accession": accession,
                    "validation_status": "missing_files",
                    "valid": False,
                    "files_checked": len(paths) - len(missing),
                    "read_counts": [],
                    "paths": [str(p) for p in paths],
                    "error": error_msg,
                }
            )
            continue

        empty_files = [str(p) for p in paths if p.stat().st_size == 0]
        if empty_files:
            error_msg = f"Empty file (0 bytes): {', '.join(empty_files)}"
            if database is not None and accession:
                database.set_download(accession, "failed", [str(p) for p in paths], error_msg, [])
                database.record_statuses([(accession, "FAILED", {"error": error_msg, "validation": True})])
            results.append(
                {
                    "run_accession": accession,
                    "validation_status": "empty_file",
                    "valid": False,
                    "files_checked": len(paths),
                    "read_counts": [],
                    "paths": [str(p) for p in paths],
                    "error": error_msg,
                }
            )
            continue

        try:
            read_counts = _validated_read_counts(
                paths, str(record.get("library_layout", ""))
            )
            actual_checksums = [_md5(p) for p in paths]
            recorded_checksums = (dl.get("checksums") if dl else None) or record.get("download_checksums") or []
            if recorded_checksums and len(recorded_checksums) == len(actual_checksums):
                if [c.lower() for c in actual_checksums] != [str(c).lower() for c in recorded_checksums]:
                    raise ValueError("Checksum mismatch against recorded download MD5")
            # Repository MD5 and compressed byte sizes describe ENA files.
            # SRA-converted FASTQs are regenerated and therefore have different
            # compressed bytes; their integrity is checked structurally above
            # and against the checksums recorded at conversion time.
            if not is_sra_download:
                _, md5s, sizes = _fastq_sources(record)
                expected_md5s = [
                    m.strip().lower()
                    for m in md5s
                    if m.strip() and m.strip().lower() not in {"nan", "none"}
                ]
                if expected_md5s and len(expected_md5s) == len(actual_checksums):
                    if [c.lower() for c in actual_checksums] != expected_md5s:
                        raise ValueError("Checksum mismatch against repository MD5")
                expected_sizes = [
                    int(value.strip()) for value in sizes if value.strip().isdigit()
                ]
                if expected_sizes and len(expected_sizes) == len(paths):
                    actual_sizes = [path.stat().st_size for path in paths]
                    if actual_sizes != expected_sizes:
                        raise ValueError(
                            f"File size mismatch: {actual_sizes} != {expected_sizes}"
                        )
        except (OSError, ValueError) as exc:
            error_msg = str(exc)
            if database is not None and accession:
                database.set_download(accession, "failed", [str(p) for p in paths], error_msg, [])
                database.record_statuses([(accession, "FAILED", {"error": error_msg, "validation": True})])
            results.append(
                {
                    "run_accession": accession,
                    "validation_status": "invalid",
                    "valid": False,
                    "files_checked": len(paths),
                    "read_counts": [],
                    "paths": [str(p) for p in paths],
                    "error": error_msg,
                }
            )
            continue

        if database is not None and accession:
            database.set_download(accession, "downloaded", [str(p) for p in paths], "", actual_checksums)
            database.record_statuses([(accession, "VALIDATED", {"paths": [str(p) for p in paths]})])
        results.append(
            {
                "run_accession": accession,
                "validation_status": "valid",
                "valid": True,
                "files_checked": len(paths),
                "read_counts": read_counts,
                "paths": [str(p) for p in paths],
                "error": "",
            }
        )
    return results


def write_download_results(results: list[dict], output: str | Path) -> None:
    import pandas as pd

    frame = pd.DataFrame(results)
    if frame.empty:
        frame = pd.DataFrame(
            columns=[
                "run_accession",
                "status",
                "error",
                "paths",
                "checksums",
                "download_date",
                "download_source",
                "reused",
            ]
        )
    frame.to_csv(output, index=False)
    json_path = Path(output).with_suffix(".json")
    json_path.write_text(json.dumps(results, indent=2), encoding="utf-8")

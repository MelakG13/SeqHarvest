"""Shared HTTP session: retries, exponential backoff, Retry-After, resumable file download."""

from __future__ import annotations

import hashlib
import logging
import os
import shutil
import time
from pathlib import Path
from typing import Any

import requests

log = logging.getLogger("UniversalRetrieval")
RETRYABLE = {408, 425, 429, 500, 502, 503, 504}


class HttpClient:
    def __init__(self, retries: int = 5, backoff_initial: float = 1.0, backoff_max: float = 60.0,
                 connect_timeout: float = 30, read_timeout: float = 600, min_interval: float = 0.0,
                 user_agent: str = "universal-pathogen-retrieval/0.2", sleep=time.sleep):
        self.retries, self.backoff_initial, self.backoff_max = retries, backoff_initial, backoff_max
        self.timeout = (connect_timeout, read_timeout)
        self.min_interval = min_interval
        self._last = 0.0
        self._sleep = sleep
        self.session = requests.Session()
        self.session.headers["User-Agent"] = user_agent

    def _pace(self) -> None:
        wait = self.min_interval - (time.monotonic() - self._last)
        if wait > 0:
            self._sleep(wait)
        self._last = time.monotonic()

    def _delay(self, attempt: int, response: requests.Response | None) -> float:
        if response is not None and response.headers.get("Retry-After", "").isdigit():
            return min(float(response.headers["Retry-After"]), self.backoff_max)
        return min(self.backoff_initial * (2 ** attempt), self.backoff_max)

    def request(self, method: str, url: str, retries: int | None = None, **kwargs: Any) -> requests.Response:
        kwargs.setdefault("timeout", self.timeout)
        last_exc: Exception | None = None
        retries = self.retries if retries is None else retries
        for attempt in range(retries + 1):
            self._pace()
            response = None
            try:
                response = self.session.request(method, url, **kwargs)
                if response.status_code not in RETRYABLE:
                    response.raise_for_status()
                    return response
                last_exc = requests.HTTPError(f"HTTP {response.status_code} for {url}", response=response)
            except (requests.ConnectionError, requests.Timeout) as exc:
                last_exc = exc
            except requests.HTTPError:
                raise  # non-retryable status (404, 403 ...): caller decides; never silently swallowed
            if attempt < retries:
                delay = self._delay(attempt, response)
                log.warning("Retry %d/%d for %s in %.1fs (%s)", attempt + 1, retries, url, delay, last_exc)
                self._sleep(delay)
        raise last_exc  # type: ignore[misc]

    def get_json(self, url: str, params: dict[str, Any] | None = None) -> Any:
        return self.request("GET", url, params=params).json()

    def download(self, url: str, dest: Path, expected_size: int | None = None, expected_md5: str | None = None,
                 params: dict[str, Any] | None = None) -> Path:
        """Resumable download to dest via dest.part. Verifies size/md5 when given. Skips valid existing file."""
        dest = Path(dest)
        dest.parent.mkdir(parents=True, exist_ok=True)
        if dest.exists() and dest.stat().st_size > 0 and _matches(dest, expected_size, expected_md5):
            return dest
        part = dest.with_name(dest.name + ".part")
        free = shutil.disk_usage(dest.parent).free
        need = (expected_size or 0) - (part.stat().st_size if part.exists() else 0)
        if expected_size and free < need * 1.1:
            raise OSError(f"Insufficient disk space for {dest.name}: need {need}, free {free}")
        for attempt in range(self.retries + 1):
            offset = part.stat().st_size if part.exists() else 0
            headers = {"Range": f"bytes={offset}-"} if offset else {}
            try:
                self._pace()
                with self.session.get(url, params=params, headers=headers, stream=True, timeout=self.timeout) as r:
                    if r.status_code == 416:  # already complete on disk
                        break
                    if r.status_code in RETRYABLE:
                        raise requests.HTTPError(f"HTTP {r.status_code}", response=r)
                    r.raise_for_status()
                    mode = "ab" if offset and r.status_code == 206 else "wb"
                    with open(part, mode) as fh:
                        for chunk in r.iter_content(1 << 20):
                            fh.write(chunk)
                break
            except (requests.ConnectionError, requests.Timeout, requests.HTTPError, requests.exceptions.ChunkedEncodingError) as exc:
                status = getattr(getattr(exc, "response", None), "status_code", None)
                if status is not None and status not in RETRYABLE:
                    raise
                if attempt >= self.retries:
                    raise
                delay = min(self.backoff_initial * (2 ** attempt), self.backoff_max)
                log.warning("Download retry %d/%d for %s in %.1fs (%s)", attempt + 1, self.retries, dest.name, delay, exc)
                self._sleep(delay)
        if not _matches(part, expected_size, expected_md5):
            bad = part.with_name(part.name + ".corrupt")
            os.replace(part, bad)
            raise OSError(f"Integrity check failed for {dest.name}; kept as {bad.name}")
        os.replace(part, dest)
        return dest


def _matches(path: Path, size: int | None, md5: str | None) -> bool:
    if size is not None and path.stat().st_size != int(size):
        return False
    return md5 is None or md5_file(path) == md5.lower()


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()

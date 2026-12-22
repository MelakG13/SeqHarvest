"""
checkpoint.py
-------------
JSON-based checkpointing and caching system.
Allows the pipeline to resume from any completed step without re-downloading
or re-querying remote APIs.
"""

from __future__ import annotations
import json
import hashlib
import time
from datetime import datetime
from pathlib import Path
from typing import Any, Optional

from .logger_setup import get_logger

log = get_logger()


class CheckpointManager:
    """
    Lightweight JSON-based checkpoint store.

    Directory layout under *base_dir*:
        checkpoints/
            state.json          ← step-completion registry
            cache/
                <key>.json      ← arbitrary cached objects
    """

    STATE_FILE = "state.json"

    def __init__(self, base_dir: str | Path | None = None) -> None:
        if base_dir is None:
            from .output_paths import default_output_root
            base_dir = default_output_root() / "cache"
        self.base_dir = Path(base_dir)
        self.checkpoint_dir = self.base_dir / "checkpoints"
        self.cache_dir = self.base_dir / "cache"
        self.checkpoint_dir.mkdir(parents=True, exist_ok=True)
        self.cache_dir.mkdir(parents=True, exist_ok=True)

        self._state_path = self.checkpoint_dir / self.STATE_FILE
        self._state: dict[str, Any] = self._load_state()

    # ── State management ──────────────────────────────────────────────────────

    def _load_state(self) -> dict[str, Any]:
        if self._state_path.exists():
            try:
                data = json.loads(self._state_path.read_text())
                log.info("Checkpoint state loaded (%d entries)", len(data.get("steps", {})))
                return data
            except json.JSONDecodeError:
                log.warning("Corrupt checkpoint state – starting fresh")
        return {"steps": {}, "meta": {"created": datetime.utcnow().isoformat()}}

    def _save_state(self) -> None:
        self._state["meta"]["last_updated"] = datetime.utcnow().isoformat()
        self._state_path.write_text(
            json.dumps(self._state, indent=2, default=str), encoding="utf-8"
        )

    def mark_complete(self, step: str, metadata: dict | None = None) -> None:
        """Record that *step* has finished successfully."""
        self._state.setdefault("steps", {})[step] = {
            "status": "complete",
            "completed_at": datetime.utcnow().isoformat(),
            "metadata": metadata or {},
        }
        self._save_state()
        log.info("✔ Checkpoint: step '%s' marked complete", step)

    def mark_failed(self, step: str, error: str = "") -> None:
        self._state.setdefault("steps", {})[step] = {
            "status": "failed",
            "failed_at": datetime.utcnow().isoformat(),
            "error": error,
        }
        self._save_state()
        log.warning("✘ Checkpoint: step '%s' marked FAILED: %s", step, error)

    def is_complete(self, step: str) -> bool:
        return (
            self._state.get("steps", {}).get(step, {}).get("status") == "complete"
        )

    def reset_step(self, step: str) -> None:
        self._state.get("steps", {}).pop(step, None)
        self._save_state()
        log.info("↺ Checkpoint: step '%s' reset", step)

    def reset_all(self) -> None:
        self._state = {"steps": {}, "meta": {"created": datetime.utcnow().isoformat()}}
        self._save_state()
        log.warning("All checkpoints cleared")

    def summary(self) -> dict[str, str]:
        return {k: v["status"] for k, v in self._state.get("steps", {}).items()}

    # ── Cache management ──────────────────────────────────────────────────────

    def _cache_key(self, key: str) -> str:
        return hashlib.md5(key.encode()).hexdigest()

    def cache_set(self, key: str, value: Any, ttl_hours: float = 48.0) -> None:
        """Persist *value* to disk cache under *key* with optional TTL."""
        cfile = self.cache_dir / f"{self._cache_key(key)}.json"
        payload = {
            "key": key,
            "value": value,
            "cached_at": time.time(),
            "ttl_seconds": ttl_hours * 3600,
        }
        cfile.write_text(json.dumps(payload, default=str), encoding="utf-8")

    def cache_get(self, key: str) -> Optional[Any]:
        """Retrieve cached value or None if missing / expired."""
        cfile = self.cache_dir / f"{self._cache_key(key)}.json"
        if not cfile.exists():
            return None
        try:
            payload = json.loads(cfile.read_text())
            age = time.time() - payload["cached_at"]
            if age > payload["ttl_seconds"]:
                log.debug("Cache expired for key '%s'", key)
                cfile.unlink(missing_ok=True)
                return None
            return payload["value"]
        except (json.JSONDecodeError, KeyError):
            return None

    def cache_exists(self, key: str) -> bool:
        return self.cache_get(key) is not None

    def cache_invalidate(self, key: str) -> None:
        cfile = self.cache_dir / f"{self._cache_key(key)}.json"
        cfile.unlink(missing_ok=True)

    # ── Download tracking ─────────────────────────────────────────────────────

    def mark_downloaded(self, accession: str, path: str, checksum: str = "") -> None:
        downloads = self._state.setdefault("downloads", {})
        downloads[accession] = {
            "path": path,
            "checksum": checksum,
            "downloaded_at": datetime.utcnow().isoformat(),
        }
        self._save_state()

    def is_downloaded(self, accession: str) -> bool:
        rec = self._state.get("downloads", {}).get(accession, {})
        if not rec:
            return False
        # Verify the file still exists on disk
        return Path(rec.get("path", "")).exists()

    def get_download_path(self, accession: str) -> Optional[str]:
        rec = self._state.get("downloads", {}).get(accession, {})
        return rec.get("path")

    def downloaded_accessions(self) -> set[str]:
        return set(self._state.get("downloads", {}).keys())

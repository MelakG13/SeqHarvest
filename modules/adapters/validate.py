"""FASTA validation (plain or gzip) and basic sequence statistics."""

from __future__ import annotations

import gzip
import re
from pathlib import Path

_NUC = re.compile(r"^[ACGTUNRYKMSWBDHVacgtunrykmswbdhv\-\*\.]+$")


def validate_fasta(path: Path) -> dict:
    """Return {valid, n_sequences, total_length, ambiguous_fraction, error}. Never raises on bad content."""
    try:
        with open(path, "rb") as probe:
            is_gz = probe.read(2) == b"\x1f\x8b"   # magic bytes, not the file name (.part files)
    except OSError as exc:
        return _bad(f"unreadable: {exc}")
    opener = gzip.open if is_gz else open
    n_seq = total = amb = 0
    in_seq = False
    try:
        with opener(path, "rt") as fh:
            for lineno, line in enumerate(fh, 1):
                line = line.rstrip("\r\n")
                if not line:
                    continue
                if line.startswith(">"):
                    n_seq += 1
                    in_seq = True
                    continue
                if not in_seq:
                    return _bad(f"sequence data before first header (line {lineno})")
                if not _NUC.match(line):
                    return _bad(f"invalid characters on line {lineno}")
                total += len(line)
                amb += sum(1 for c in line.upper() if c not in "ACGTU")
    except (OSError, EOFError, UnicodeDecodeError) as exc:
        return _bad(f"unreadable: {exc}")
    if n_seq == 0 or total == 0:
        return _bad("no sequence records")
    return {"valid": True, "n_sequences": n_seq, "total_length": total,
            "ambiguous_fraction": amb / total, "error": ""}


def _bad(msg: str) -> dict:
    return {"valid": False, "n_sequences": 0, "total_length": 0, "ambiguous_fraction": None, "error": msg}

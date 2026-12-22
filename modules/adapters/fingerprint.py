"""Sequence fingerprints for duplicate detection. Headers are ignored; line wrapping never matters."""

from __future__ import annotations

import gzip
import hashlib
from pathlib import Path
from typing import Iterator

_COMP = str.maketrans("ACGTRYKMBDHVN", "TGCAYRMKVHDBN")


def _records(path: Path) -> Iterator[str]:
    with open(path, "rb") as probe:
        gz = probe.read(2) == b"\x1f\x8b"
    with (gzip.open(path, "rt") if gz else open(path, "rt")) as fh:
        parts: list[str] = []
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if parts:
                    yield "".join(parts)
                parts = []
            elif line:
                parts.append(line)
        if parts:
            yield "".join(parts)


def canonical(seq: str) -> str:
    """Case-folded, U->T, and strand-independent (lexicographically smaller of seq and its reverse complement)."""
    s = seq.upper().replace("U", "T")
    rc = s.translate(_COMP)[::-1]
    return min(s, rc)


def _digest(items: list[str]) -> str:
    h = hashlib.sha256()
    for item in sorted(items):
        h.update(item.encode())
        h.update(b"\n")
    return h.hexdigest()


def fingerprint_fasta(path: Path) -> dict[str, str | int]:
    """file_sha256: raw bytes. sequence_sha256: exact residues (case-sensitive, orientation as given, order-independent).
    sequence_sha256_normalized: case/U-T/strand-normalized. Both are order-independent across records."""
    file_h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            file_h.update(block)
    exact, norm, n = [], [], 0
    for seq in _records(path):
        n += 1
        exact.append(hashlib.sha256(seq.encode()).hexdigest())
        norm.append(hashlib.sha256(canonical(seq).encode()).hexdigest())
    return {"file_sha256": file_h.hexdigest(), "sequence_sha256": _digest(exact),
            "sequence_sha256_normalized": _digest(norm), "n_records": n}

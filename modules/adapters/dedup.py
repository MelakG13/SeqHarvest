"""Cross-repository duplicate grouping. Records are annotated, never removed."""

from __future__ import annotations

import hashlib
import re
from collections import defaultdict
from typing import Iterable

from .schema import StandardRecord

_VERSION = re.compile(r"\.\d+$")


def _insdc_key(acc: str) -> str:
    """INSDC accession without version; WGS contig/master accessions collapse to their 6-letter project prefix."""
    acc = _VERSION.sub("", (acc or "").strip())
    m = re.match(r"^([A-Z]{4}|[A-Z]{6})\d{2}\d{6,}$", acc)  # e.g. JABTWK010000031, JABTWK000000000
    return m.group(1) if m else acc


ORDER = ["assembly_pair", "run_accession", "read_checksum", "insdc", "file_checksum", "sequence_exact", "sequence_normalized", "biosample_length"]


def bucket_keys(r: StandardRecord) -> list[tuple]:
    """Evidence keys of one record. Two records sharing any key (same data_type) are duplicates of each other.

    assembly_pair        - same GCA/GCF accession number (GenBank<->RefSeq pairs)
    run_accession        - same SRA/ENA/DDBJ run accession reported by more than one repository (raw reads)
    read_checksum        - raw reads whose complete set of files has identical md5 sums (identical data under two accessions)
    insdc                - same INSDC accession (version ignored)
    file_checksum        - identical downloaded file
    sequence_exact       - identical residues (headers and line wrapping ignored)
    sequence_normalized  - identical after case, U/T and strand normalization
    biosample_length     - same BioSample and identical sequence length (genomes)
    A shared BioSample, BioProject or similar metadata alone is NOT treated as duplication
    (re-sequencing, several runs per sample, multi-assembly samples). Raw reads are never grouped by metadata similarity.
    """
    dt, keys = r.data_type, []
    if r.assembly_accession:
        keys.append(("assembly_pair", dt, re.sub(r"^GC[AF]_", "", _VERSION.sub("", r.assembly_accession))))
    if r.genbank_accession.startswith("GCA_"):
        keys.append(("assembly_pair", dt, re.sub(r"^GC[AF]_", "", _VERSION.sub("", r.genbank_accession))))
    if r.genbank_accession and not r.genbank_accession.startswith("GC"):
        keys.append(("insdc", dt, _insdc_key(r.genbank_accession)))
    if r.checksum and r.file_path:
        keys.append(("file_checksum", dt, r.checksum))
    if r.data_type == "raw_reads" and r.sra_accession:
        keys.extend(("run_accession", dt, run.strip()) for run in r.sra_accession.split(";") if run.strip())
    if r.data_type == "raw_reads":
        parts = sorted(p.replace("md5:", "").strip().lower() for p in (r.expected_checksum or r.checksum or "").split(";"))
        if parts and all(len(p) == 32 for p in parts):          # every file has a published md5: identical files = identical data
            keys.append(("read_checksum", dt, ";".join(parts)))
    if r.sequence_sha256:
        keys.append(("sequence_exact", dt, r.sequence_sha256))
    if r.sequence_sha256_normalized:
        keys.append(("sequence_normalized", dt, r.sequence_sha256_normalized))
    if r.biosample_accession and r.genome_length:
        keys.append(("biosample_length", dt, r.biosample_accession, r.genome_length))
    return keys


def resolve_groups(buckets: Iterable[tuple[tuple, Iterable]]) -> tuple[dict, dict]:
    """buckets: (key, member ids). Returns (components: root -> sorted ids, evidence: id -> {bases}).
    Only ids that share at least one key appear, so memory is proportional to the number of duplicates."""
    parent: dict = {}

    def find(i):
        parent.setdefault(i, i)
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    evidence: dict = defaultdict(set)
    for key, ids in buckets:
        ids = list(dict.fromkeys(ids))
        if len(ids) < 2:
            continue
        for j in ids:
            evidence[j].add(key[0])
        root = find(ids[0])
        for j in ids[1:]:
            rj = find(j)
            if rj != root:
                keep = min(root, rj, key=str)
                parent[max(root, rj, key=str)] = keep
                root = keep
    comps: dict = defaultdict(list)
    for i in list(parent):
        comps[find(i)].append(i)
    return comps, evidence


def group_id(members: Iterable[tuple[str, str]]) -> str:
    return "DUP_" + hashlib.sha1("|".join(sorted(f"{a}:{b}" for a, b in members)).encode()).hexdigest()[:16]


def preferred_key(repository: str, accession: str, priority: dict[str, int], direct: bool = True) -> tuple:
    """Lower is preferred: a record with a direct file URL first (raw reads: ENA serves FASTQ, the others only the SRA
    route), then configured repository priority, then RefSeq (GCF_) over GenBank, then accession."""
    return (0 if direct else 1, priority.get(repository, 99), 0 if accession.startswith("GCF_") else 1, accession)


def _direct(r: StandardRecord) -> bool:
    return r.data_type != "raw_reads" or bool((r.file_url or "").strip())


def group_duplicates(records: list[StandardRecord], repository_priority: Iterable[str] = ()) -> list[dict]:
    """Annotate duplicate_group_id/duplicate_basis/preferred in place; return a decision log (one row per grouped record).
    Records are never removed. Evidence rules: see `bucket_keys`."""
    buckets: dict[tuple, list[int]] = defaultdict(list)
    for i, r in enumerate(records):
        for key in bucket_keys(r):
            buckets[key].append(i)
    comps, evidence = resolve_groups(buckets.items())
    priority = {name: rank for rank, name in enumerate(repository_priority)}
    for r in records:
        r.preferred, r.duplicate_group_id, r.duplicate_basis = False, "", ""
    log: list[dict] = []
    for idx in comps.values():
        gid = group_id((records[i].repository, records[i].accession) for i in idx)
        best = min(idx, key=lambda i: preferred_key(records[i].repository, records[i].accession, priority, _direct(records[i])))
        records[best].preferred = True
        for i in sorted(idx):
            basis = next((k for k in ORDER if k in evidence[i]), "transitive")
            records[i].duplicate_group_id, records[i].duplicate_basis = gid, basis
            log.append({"duplicate_group_id": gid, "repository": records[i].repository, "accession": records[i].accession,
                        "basis": basis, "group_size": len(idx),
                        "decision": "preferred_representative" if i == best else "duplicate_retained_with_provenance"})
    return log

#!/usr/bin/env python3
"""Merge per-repository standardized_metadata.tsv tables, regroup duplicates with the shared dedup module, and shard preferred records."""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from modules.adapters.dedup import group_duplicates          # noqa: E402
from modules.adapters.schema import StandardRecord           # noqa: E402

BOOLS = {"preferred"}
INTS = {"genome_length", "file_size"}


def read_table(path: Path) -> list[StandardRecord]:
    out = []
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            kw = {k: v for k, v in row.items() if k in StandardRecord.__dataclass_fields__ and k not in ("raw_metadata",)}
            for k in INTS:
                kw[k] = int(float(kw[k])) if kw.get(k) not in (None, "") else None
            for k in ("completeness", "ambiguous_fraction"):
                kw[k] = float(kw[k]) if kw.get(k) not in (None, "") else None
            kw["preferred"] = str(kw.get("preferred", "")).lower() == "true"
            out.append(StandardRecord(**kw))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("tables", nargs="*")
    ap.add_argument("--out-prefix", default=".")
    ap.add_argument("--priority", default="NCBI_Virus,NCBI_Datasets,Pathoplexus,BV-BRC,ENA,NCBI_SRA,DDBJ,NCBI")
    ap.add_argument("--shard", help="merged table to split into shard_N.txt (preferred records only)")
    ap.add_argument("--n", type=int, default=4)
    a = ap.parse_args()

    if a.shard:
        rows = [r for r in csv.DictReader(open(a.shard, encoding="utf-8"), delimiter="\t")
                if not r["duplicate_group_id"] or r["preferred"].lower() == "true"]
        rows = list({(r["repository"], r["accession"]): r for r in rows}.values())   # overlapping tasks: one job per record
        for i in range(a.n):
            Path(f"shard_{i}.txt").write_text("".join(f"{r['repository']}\t{r['accession']}\n" for r in rows[i::a.n]))
        return 0

    records: list[StandardRecord] = []
    for t in a.tables:
        records += read_table(Path(t))
    for r in records:            # discard per-repository groups; regroup across all repositories
        r.duplicate_group_id = r.duplicate_basis = ""
    log = group_duplicates(records, repository_priority=a.priority.split(","))
    prefix = Path(a.out_prefix)
    cols = StandardRecord.column_names()
    with open(prefix / "merged_metadata.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); w.writeheader()
        for r in records: w.writerow(r.to_row())
    if log:
        with open(prefix / "duplicate_groups.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(log[0]), delimiter="\t"); w.writeheader(); w.writerows(log)
    else:
        (prefix / "duplicate_groups.tsv").write_text("")
    (prefix / "merge_summary.json").write_text(json.dumps({
        "records": len(records), "duplicate_groups": len({r.duplicate_group_id for r in records if r.duplicate_group_id}),
        "preferred_or_unique": sum(1 for r in records if not r.duplicate_group_id or r.preferred)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Compare the raw-read repositories of one finished `pipeline.py genomes` run, or probe DDBJ's live API.

    python validation/compare_repositories.py RUN_DIR                 # table from RUN_DIR/reports + RUN_DIR/metadata
    python validation/compare_repositories.py RUN_DIR --csv out.csv   # also write the per-run table
    python validation/compare_repositories.py --probe-ddbj [--taxid 470]   # needs network access to ddbj.nig.ac.jp

RUN_DIR is the output folder of a run such as
    python pipeline.py genomes --organism "Acinetobacter baumannii" --data-type raw_reads --continent Africa \
        --library-strategy WGS --repository auto --metadata-only --output-dir RUN_DIR
The comparison is recomputed from the standardized metadata (not copied from the summary), so it cross-checks the report.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


def compare(run: Path) -> dict:
    summary = json.loads((run / "reports" / "retrieval_summary.json").read_text())
    rows = list(csv.DictReader(open(run / "metadata" / "standardized_metadata.tsv", encoding="utf-8"), delimiter="\t"))
    by_repo: dict[str, list[dict]] = defaultdict(list)
    group_repos: dict[str, set[str]] = defaultdict(set)
    for r in rows:
        g = r["duplicate_group_id"] or f"{r['repository']}:{r['accession']}"
        by_repo[r["repository"]].append(r)
        group_repos[g].add(r["repository"])
    discovery: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for r in rows:
        discovery[r["repository"]][r.get("discovery_method") or "query"] += 1
    out = {"discovery_by_repository": {k: dict(v) for k, v in discovery.items()},
           "reconciliation": summary.get("reconciliation", {}), "repositories": {}, "status": summary.get("repository_status", {}), "completeness": summary.get("completeness", {})}
    for repo, rs in sorted(by_repo.items()):
        groups = {r["duplicate_group_id"] or f"{r['repository']}:{r['accession']}" for r in rs}
        out["repositories"][repo] = {
            "records": len(rs), "unique_runs": len({r["accession"] for r in rs}),
            "unique_samples": len({r["biosample_accession"] or r["sample_id"] or r["accession"] for r in rs}),
            "only_in_this_repository": sum(1 for g in groups if group_repos[g] == {repo}),
            "shared_with_another": sum(1 for g in groups if len(group_repos[g]) > 1),
            "direct_fastq_url": sum(1 for r in rs if r["file_url"]), "sra_route_only": sum(1 for r in rs if not r["file_url"]),
            "missing_country": sum(1 for r in rs if not r["country"]), "missing_collection_date": sum(1 for r in rs if not r["collection_date"]),
        }
    all_groups = list(group_repos.values())
    out["overall"] = {
        "unique_runs_after_dedup": len(all_groups),
        "unique_samples": len({r["biosample_accession"] or r["sample_id"] or r["accession"] for r in rows}),
        "in_all_searched": sum(1 for g in all_groups if g >= set(by_repo)),
        "in_exactly_one": sum(1 for g in all_groups if len(g) == 1),
        "downloadable_direct_fastq": len({g for r in rows for g in [r["duplicate_group_id"] or r["accession"]] if r["file_url"]}),
    }
    pair = defaultdict(int)
    for g in all_groups:
        names = sorted(g)
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                pair[f"{names[i]} & {names[j]}"] += 1
    out["overlap_pairs"] = dict(pair)
    out["not_retrieved"] = {n: st.get("error") or "; ".join(st.get("notes", [])) for n, st in out["status"].items()
                            if st.get("status") not in ("succeeded", "succeeded_with_fallback", "no_records", "not_applicable")}
    return out


def show(c: dict) -> None:
    print(f"{'repository':<12}{'records':>9}{'runs':>8}{'samples':>9}{'only here':>10}{'shared':>8}{'FASTQ url':>10}{'SRA only':>9}{'no country':>11}{'no date':>9}")
    for repo, v in c["repositories"].items():
        print(f"{repo:<12}{v['records']:>9}{v['unique_runs']:>8}{v['unique_samples']:>9}{v['only_in_this_repository']:>10}"
              f"{v['shared_with_another']:>8}{v['direct_fastq_url']:>10}{v['sra_route_only']:>9}{v['missing_country']:>11}{v['missing_collection_date']:>9}")
    print("\noverall:", json.dumps(c["overall"]))
    print("overlap :", json.dumps(c["overlap_pairs"]))
    print("status  :", {k: v.get("status") for k, v in c["status"].items()})
    for n, why in c["not_retrieved"].items():
        print(f"NOT RETRIEVED  {n}: {why[:300]}")
    print("\ndiscovery method per repository (query / reconciliation / expansion):", json.dumps(c.get("discovery_by_repository", {})))
    rec = c.get("reconciliation") or {}
    if rec:
        print("reconciliation:", rec.get("statement", ""))
        for n, why in (rec.get("repositories_that_could_not_be_checked") or {}).items():
            print(f"COULD NOT CHECK {n}: {why.get('runs_not_checked')} runs - {str(why.get('reason'))[:200]}")
    print("\n" + c["completeness"].get("statement", ""))


def probe_ddbj(taxid: int) -> int:
    from modules.ddbj_client import DdbjClient
    client = DdbjClient()
    try:
        got = []
        for row in client.search_runs(taxid=taxid, max_results=3):
            got.append(row)
    except Exception as exc:  # noqa: BLE001
        print(f"DDBJ probe FAILED: {type(exc).__name__}: {exc}\nAdjust adapters.ddbj options (base_url/run_path/param names) or modules/ddbj_client.py.")
        return 1
    print(f"DDBJ probe OK: {len(got)} run(s); service total reported: {client.total_reported}")
    for r in got:
        print({k: r[k] for k in ("run_accession", "biosample_accession", "bioproject_accession", "organism", "library_strategy", "instrument_platform")})
    if got and got[0].get("biosample_accession"):
        print("BioSample attributes:", client.biosample(got[0]["biosample_accession"]))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run_dir", nargs="?")
    ap.add_argument("--csv")
    ap.add_argument("--probe-ddbj", action="store_true")
    ap.add_argument("--taxid", type=int, default=470)
    a = ap.parse_args()
    if a.probe_ddbj:
        return probe_ddbj(a.taxid)
    if not a.run_dir:
        ap.error("RUN_DIR or --probe-ddbj required")
    c = compare(Path(a.run_dir))
    show(c)
    if a.csv:
        with open(a.csv, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            keys = ["records", "unique_runs", "unique_samples", "only_in_this_repository", "shared_with_another", "direct_fastq_url",
                    "sra_route_only", "missing_country", "missing_collection_date"]
            w.writerow(["repository", *keys])
            for repo, v in c["repositories"].items():
                w.writerow([repo, *[v[k] for k in keys]])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

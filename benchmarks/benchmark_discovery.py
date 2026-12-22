#!/usr/bin/env python3
"""Reproducible synthetic SQLite discovery benchmark; not a live API test."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import time
import tracemalloc
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from pipeline.modules.database import RunDatabase
from pipeline.modules.discovery import SequenceRepositoryClient
from pipeline.pipeline import filter_records


def _record(index: int, provider: str) -> dict[str, Any]:
    accession = f"SRR{index:09d}"
    return {
        "run_accession": accession,
        "source_database": provider,
        "biosample_accession": f"SAMN{index:09d}",
        "bioproject_accession": "PRJNA_SYNTHETIC",
        "experiment_accession": f"SRX{index:09d}",
        "organism": "Synthetic species",
        "taxid": 999999,
        "country": "Kenya",
        "collection_country": "Kenya",
        "library_strategy": "WGS",
        "library_layout": "PAIRED",
        "sequencing_platform": "ILLUMINA",
        "instrument_model": "Synthetic sequencer",
        "read_count": "1000",
        "base_count": "150000",
        "fastq_ftp": f"https://example.invalid/{accession}_1.fastq.gz",
        "raw_provider_metadata": {
            "run": accession,
            "provider": provider,
            "synthetic": True,
        },
    }


def _measure(size: int) -> dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix=f"wgs-benchmark-{size}-") as directory:
        db_path = Path(directory) / "runs.sqlite"
        database = RunDatabase(db_path)
        search_id = f"bench-{size}"
        database.create_discovery_search(
            search_id,
            f"synthetic-{size}",
            {"synthetic": True, "canonical_runs": size},
            ["NCBI", "ENA"],
        )
        tracemalloc.start()

        started = time.perf_counter()
        page_size = 500
        page = 0
        for offset in range(0, size, page_size):
            batch = [
                _record(index, "NCBI")
                for index in range(offset, min(offset + page_size, size))
            ]
            database.save_discovery_page(
                search_id,
                "NCBI",
                batch,
                {"synthetic": True},
                {"retstart": min(offset + len(batch), size)},
                page,
            )
            page += 1
        ncbi_ingest_seconds = time.perf_counter() - started

        started = time.perf_counter()
        overlap_count = size // 10
        for offset in range(0, overlap_count, page_size):
            batch = [
                _record(index, "ENA")
                for index in range(offset, min(offset + page_size, overlap_count))
            ]
            database.save_discovery_page(
                search_id,
                "ENA",
                batch,
                {"synthetic": True},
                {"offset": min(offset + len(batch), overlap_count)},
                page,
            )
            page += 1
        ena_ingest_seconds = time.perf_counter() - started

        started = time.perf_counter()
        with database._connect() as connection:
            search_counts = connection.execute(
                """SELECT COUNT(*) AS provider_records,
                          COUNT(DISTINCT run_accession) AS unique_runs
                   FROM discovery_records WHERE search_id=?""",
                (search_id,),
            ).fetchone()
            indexed_search_count = search_counts["unique_runs"]
            provider_record_count = search_counts["provider_records"]
        search_seconds = time.perf_counter() - started

        database.set_discovery_provider_status(search_id, "NCBI", "COMPLETE")
        database.set_discovery_provider_status(search_id, "ENA", "COMPLETE")
        client = SequenceRepositoryClient()
        started = time.perf_counter()
        reconciled = client.search(
            {
                "organism": {},
                "search": {
                    "sources": ["ENA", "NCBI"],
                    "library_strategy": "WGS",
                    "max_results": None,
                },
                "geography": {},
            },
            [999999],
            database=database,
            search_id=search_id,
            resume=True,
        )
        resume_seconds = time.perf_counter() - started
        reconciliation_seconds = client.last_search_stats["reconciliation_seconds"]

        started = time.perf_counter()
        filtered = filter_records(
            reconciled,
            {
                "search": {"library_strategy": "WGS", "max_results": None},
                "geography": {"countries": ["Kenya"]},
            },
        )
        filtering_seconds = time.perf_counter() - started

        started = time.perf_counter()
        snapshot_id = database.save_search(
            {"synthetic": True, "discovery_status": "COMPLETE"},
            filtered,
            search_id=f"snap-{size}",
        )
        snapshot_seconds = time.perf_counter() - started

        database_size = db_path.stat().st_size
        _, peak_traced_bytes = tracemalloc.get_traced_memory()
        tracemalloc.stop()

        return {
            "synthetic_canonical_runs_requested": size,
            "provider_records_ingested": provider_record_count,
            "reconciled_unique_runs": len(reconciled),
            "filtered_runs": len(filtered),
            "snapshot_id": snapshot_id,
            "indexed_search_count": indexed_search_count,
            "ncbi_ingest_seconds": round(ncbi_ingest_seconds, 3),
            "ena_ingest_seconds": round(ena_ingest_seconds, 3),
            "search_query_seconds": round(search_seconds, 3),
            "reconciliation_seconds": round(reconciliation_seconds, 3),
            "filtering_seconds": round(filtering_seconds, 3),
            "snapshot_generation_seconds": round(snapshot_seconds, 3),
            "resume_seconds": round(resume_seconds, 3),
            "resumed_runs_returned": len(reconciled),
            "database_size_bytes": database_size,
            "peak_traced_memory_bytes": peak_traced_bytes,
            "peak_process_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            * 1024,
            "resumed_search_status": database.get_discovery_search(search_id)["status"],
        }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker-size", type=int)
    parser.add_argument(
        "--sizes", type=int, nargs="+", default=[10000, 50000, 100000]
    )
    args = parser.parse_args()
    if args.worker_size:
        print(json.dumps(_measure(args.worker_size)))
        return 0

    results = []
    for size in args.sizes:
        completed = subprocess.run(
            [
                sys.executable,
                str(Path(__file__).resolve()),
                "--worker-size",
                str(size),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        results.append(json.loads(completed.stdout))
    print(json.dumps({"benchmark_type": "synthetic_not_live", "results": results}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

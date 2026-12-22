import json
from copy import deepcopy

import pandas as pd

from pipeline.modules.database import RunDatabase
from pipeline.modules.discovery import SequenceRepositoryClient
from pipeline.pipeline import _parser, _write_metadata, _write_reports, run_pipeline


def test_empty_search_writes_valid_metadata_and_qc_reports(tmp_path):
    _write_metadata([], tmp_path)
    _write_reports([], tmp_path, discovered_count=0, excluded_count=0)

    metadata = pd.read_csv(tmp_path / "metadata" / "all_runs_metadata.csv")
    qc = json.loads((tmp_path / "reports" / "qc_summary.json").read_text())

    assert "run_accession" in metadata.columns
    assert "raw_ncbi_sra_metadata" in metadata.columns
    assert "publication_doi" in metadata.columns
    assert qc["total_datasets_discovered"] == 0
    assert qc["fastq_available"] == 0
    assert qc["datasets_by_country"] == {}
    assert (tmp_path / "reports" / "metadata_completeness.csv").exists()
    assert (tmp_path / "reports" / "duplicate_detection_report.csv").exists()


def test_qc_counts_fastq_link_availability_without_confusing_download_status(tmp_path):
    records = [
        {
            "run_accession": "ERR1",
            "country": "Exampleland",
            "organism": "Example bacterium",
            "library_layout": "PAIRED",
            "fastq_ftp": "nan",
            "fastq_available": False,
            "download_status": "not_attempted",
        },
        {
            "run_accession": "ERR2",
            "country": "Exampleland",
            "organism": "Example bacterium",
            "library_layout": "PAIRED",
            "fastq_ftp": "https://example.org/reads.fastq.gz",
            "fastq_available": True,
            "download_status": "not_attempted",
        },
    ]

    _write_reports(records, tmp_path, discovered_count=2)
    qc = json.loads((tmp_path / "reports" / "qc_summary.json").read_text())

    assert qc["fastq_available"] == 1
    assert qc["fastq_unavailable"] == 1


def test_pipeline_exports_metadata_and_reuses_cached_discovery(monkeypatch, tmp_path):
    searches = []
    records = [
        {
            "run_accession": "ERR1",
            "organism": "Escherichia coli",
            "taxid": "562",
            "country": "Kenya",
            "library_strategy": "WGS",
            "library_layout": "PAIRED",
            "sequencing_platform": "ILLUMINA",
            "instrument_model": "Illumina NovaSeq X Plus",
            "fastq_ftp": "",
            "source_database": "ENA",
        }
    ]

    def fake_search(_client, config, taxids, **_kwargs):
        searches.append((config, taxids))
        _client.last_search_stats = {
            "requested_max_unique_runs": config["search"]["max_results"],
            "provider_records_retrieved": {"ENA": len(records), "NCBI": 0},
            "provider_pages_requested": {"ENA": 1, "NCBI": 0},
            "provider_api_requests": {"ENA": 1, "NCBI": 0},
            "duplicate_run_records_reconciled": 0,
            "unique_canonical_runs_before_limit": len(records),
            "unique_canonical_runs_returned": len(records),
            "metadata_retrieval_failures": 0,
            "provider_limit_reached": {"ENA": False, "NCBI": False},
            "discovery_complete": True,
            "cached": False,
        }
        return records

    monkeypatch.setattr(SequenceRepositoryClient, "search", fake_search)
    config = {
        "ncbi": {"email": "", "api_key": "", "max_retries": 1},
        "organism": {"names": [], "taxids": [562], "all_organisms": False},
        "geography": {},
        "search": {
            "sources": ["ENA"],
            "discovery_mode": "bounded",
            "library_strategy": "WGS",
            "library_layout": "ANY",
            "platforms": [],
            "instrument_models": [],
            "max_results": 10,
            "cache_ttl_hours": 24,
            "exclude_missing_fastq": False,
        },
        "filters": {},
        "download": {},
        "output": {"base_dir": str(tmp_path), "log_dir": "logs"},
    }
    args = _parser().parse_args(["--metadata-only"])

    assert run_pipeline(config, args) == 0
    assert run_pipeline(deepcopy(config), args) == 0

    assert len(searches) == 1
    assert (tmp_path / "metadata" / "all_runs_metadata.csv").is_file()
    assert (tmp_path / "reports" / "qc_summary.json").is_file()
    assert (tmp_path / "reports" / "excluded_runs.csv").is_file()
    database = RunDatabase(tmp_path / "database" / "runs.sqlite")
    history = database.list_searches()
    cached_snapshot = database.get_search(history[0]["search_id"])
    fresh_snapshot = database.get_search(history[1]["search_id"])
    assert cached_snapshot["query"]["discovery_run"]["provider_records_retrieved"] == {
        "ENA": 0,
        "NCBI": 0,
    }
    assert cached_snapshot["query"]["discovery_run"]["cached"] is True
    assert fresh_snapshot["query"]["discovery_run"]["provider_records_retrieved"] == {
        "ENA": 1,
        "NCBI": 0,
    }
    assert len(history) == 2

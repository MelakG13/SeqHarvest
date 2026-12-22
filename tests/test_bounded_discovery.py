import pytest
import requests

from pipeline import pipeline as pipeline_module
from pipeline.modules.discovery import SequenceRepositoryClient
from pipeline.modules.database import RunDatabase
from pipeline.modules.discovery import ENA_URL, ProviderResponseIncomplete


class Response:
    def __init__(self, text):
        self.text = text
        self.content = text.encode()

    def raise_for_status(self):
        return None


def _runinfo(accessions):
    header = (
        "Run,Experiment,BioSample,BioProject,TaxID,ScientificName,Platform,Model,"
        "LibraryStrategy,LibrarySource,LibrarySelection,LibraryLayout,spots,bases,"
        "avgLength,ReleaseDate\n"
    )
    rows = "".join(
        f"{accession},SRX{index},SAMN{index},PRJNA1,562,Escherichia coli,"
        "ILLUMINA,MiSeq,WGS,GENOMIC,RANDOM,PAIRED,10,2500,250,2024-01-01\n"
        for index, accession in enumerate(accessions, 1)
    )
    return Response(header + rows)


def test_ncbi_limit_bounds_runinfo_and_enrichment_requests():
    class Session:
        headers = {}

        def __init__(self):
            self.calls = []

        def get(self, url, params, timeout, **_kwargs):
            self.calls.append((url, dict(params)))
            if url.endswith("esearch.fcgi"):
                return Response(
                    "<eSearchResult><Count>10000</Count><WebEnv>env</WebEnv>"
                    "<QueryKey>1</QueryKey></eSearchResult>"
                )
            if params.get("rettype") == "runinfo":
                return _runinfo(["SRR1"])
            return Response(
                '<EXPERIMENT_PACKAGE_SET><EXPERIMENT_PACKAGE><RUN_SET>'
                '<RUN accession="SRR1"/></RUN_SET></EXPERIMENT_PACKAGE>'
                "</EXPERIMENT_PACKAGE_SET>"
            )

    session = Session()
    client = SequenceRepositoryClient(session=session)

    records = client.search(
        {"organism": {}, "search": {"sources": ["NCBI"], "max_results": 1}},
        [562],
    )

    runinfo_calls = [
        params for url, params in session.calls if params.get("rettype") == "runinfo"
    ]
    metadata_calls = [
        params for url, params in session.calls if params.get("retmode") == "xml"
    ]
    assert len(records) == 1
    assert len(runinfo_calls) == 1
    assert runinfo_calls[0]["retmax"] == 1
    assert len(metadata_calls) == 1
    assert metadata_calls[0]["id"] == "SRR1"
    assert client.last_search_stats["provider_records_retrieved"]["NCBI"] == 1
    assert client.last_search_stats["ncbi_search_result_count"] == 10000
    assert client.last_search_stats["provider_limit_reached"]["NCBI"] is True


def test_ena_limit_bounds_search_page_and_metadata_enrichment():
    class Session:
        headers = {}

        def __init__(self):
            self.calls = []

        def get(self, url, params, timeout, **_kwargs):
            self.calls.append((url, dict(params)))
            if params["result"] == "read_run":
                return Response(
                    "run_accession\tsample_accession\tstudy_accession\n"
                    "ERR1\t\t\n"
                )
            raise AssertionError("No sample/project enrichment should be requested")

    session = Session()
    client = SequenceRepositoryClient(session=session)

    records = client.search(
        {
            "organism": {},
            "search": {
                "sources": ["ENA"],
                "max_results": 1,
                "library_layout": "SINGLE",
            },
        },
        [562],
    )

    query_calls = [params for _url, params in session.calls]
    assert len(records) == 1
    assert len(query_calls) == 1
    assert query_calls[0]["limit"] == 1
    assert "offset" not in query_calls[0]
    assert 'library_layout="SINGLE"' in query_calls[0]["query"]
    assert client.last_search_stats["provider_records_retrieved"]["ENA"] == 1
    assert client.last_search_stats["provider_limit_reached"]["ENA"] is True


def test_both_sources_reconcile_same_run_and_keep_same_biosample_runs(monkeypatch):
    client = SequenceRepositoryClient()
    requested_limits = []

    def ena_search(_taxids, _all, _strategy, limit, _config):
        requested_limits.append(("ENA", limit))
        return [
            {
                "run_accession": "ERR1",
                "biosample_accession": "SAME",
                "source_database": "ENA",
                "fastq_ftp": "https://example.test/ERR1.fastq.gz",
            },
            {
                "run_accession": "SRR2",
                "biosample_accession": "SAME",
                "source_database": "ENA",
            },
        ]

    def ncbi_search(_taxids, _all, _strategy, limit):
        requested_limits.append(("NCBI", limit))
        return [
            {
                "run_accession": "ERR1",
                "biosample_accession": "SAME",
                "source_database": "NCBI",
            },
            {
                "run_accession": "SRR3",
                "biosample_accession": "SAME",
                "source_database": "NCBI",
            },
        ]

    monkeypatch.setattr(client, "search_ena", ena_search)
    monkeypatch.setattr(client, "search_ncbi", ncbi_search)

    records = client.search(
        {"organism": {}, "search": {"sources": ["ENA", "NCBI"], "max_results": 3}},
        [562],
    )

    assert requested_limits == [("ENA", 3), ("NCBI", 3)]
    assert {row["run_accession"] for row in records} == {"ERR1", "SRR2", "SRR3"}
    merged = next(row for row in records if row["run_accession"] == "ERR1")
    assert merged["source_database"] == "BOTH"
    assert merged["fastq_ftp"].endswith("ERR1.fastq.gz")
    assert client.last_search_stats["provider_records_before_reconciliation"] == 4
    assert client.last_search_stats["duplicate_run_records_reconciled"] == 1
    assert client.last_search_stats["unique_canonical_runs_returned"] == 3


def test_max_unique_runs_applies_after_cross_repository_reconciliation(monkeypatch):
    client = SequenceRepositoryClient()

    monkeypatch.setattr(
        client,
        "search_ena",
        lambda *_args: [
            {"run_accession": "ERR1", "source_database": "ENA"},
            {"run_accession": "ERR2", "source_database": "ENA"},
        ],
    )
    monkeypatch.setattr(
        client,
        "search_ncbi",
        lambda *_args: [
            {"run_accession": "ERR1", "source_database": "NCBI"},
            {"run_accession": "SRR3", "source_database": "NCBI"},
        ],
    )

    records = client.search(
        {"organism": {}, "search": {"sources": ["ENA", "NCBI"], "max_results": 2}},
        [562],
    )

    assert {row["run_accession"] for row in records} == {
        "ERR1",
        "ERR2",
        "SRR3",
    }
    assert client.last_search_stats["duplicate_run_records_reconciled"] == 1
    assert client.last_search_stats["unique_canonical_runs_before_limit"] == 3


def test_source_selection_interleaves_unequal_provider_results_reproducibly(monkeypatch):
    client = SequenceRepositoryClient()
    ena_records = [
        {"run_accession": f"ERR{i}", "source_database": "ENA"}
        for i in range(1, 6)
    ]
    ncbi_records = [
        {"run_accession": f"SRR{i}", "source_database": "NCBI"}
        for i in range(1, 3)
    ]
    monkeypatch.setattr(client, "search_ena", lambda *_args: ena_records)
    monkeypatch.setattr(client, "search_ncbi", lambda *_args: ncbi_records)
    config = {
        "organism": {},
        "search": {"sources": ["ENA", "NCBI"], "max_results": 5},
    }

    first = client.search(config, [562])
    first_stats = dict(client.last_search_stats)
    second = client.search(config, [562])

    assert [row["run_accession"] for row in first] == [
        row["run_accession"] for row in second
    ]
    assert len(first) == 7
    assert first_stats["unique_runs_contributed_by_provider"] == {
        "ENA": 5,
        "NCBI": 2,
    }
    first_five_memberships = [
        row["source_databases"] for row in first[:5]
    ]
    assert abs(
        sum("ENA" in memberships for memberships in first_five_memberships)
        - sum("NCBI" in memberships for memberships in first_five_memberships)
    ) <= 1
    assert first_stats["selection_strategy"] == "deterministic_provider_interleaving"


def test_identical_cross_provider_records_count_as_shared_not_distinct(monkeypatch):
    client = SequenceRepositoryClient()
    monkeypatch.setattr(
        client,
        "search_ena",
        lambda *_args: [
            {"run_accession": "ERR1", "source_database": "ENA"},
            {"run_accession": "ERR2", "source_database": "ENA"},
        ],
    )
    monkeypatch.setattr(
        client,
        "search_ncbi",
        lambda *_args: [
            {"run_accession": "ERR1", "source_database": "NCBI"},
            {"run_accession": "ERR2", "source_database": "NCBI"},
        ],
    )

    records = client.search(
        {"organism": {}, "search": {"sources": ["ENA", "NCBI"], "max_results": 2}},
        [562],
    )

    assert {row["run_accession"] for row in records} == {"ERR1", "ERR2"}
    assert all(row["source_database"] == "BOTH" for row in records)
    assert client.last_search_stats["duplicate_run_records_reconciled"] == 2
    assert client.last_search_stats["selected_run_memberships_by_provider"] == {
        "ENA": 2,
        "NCBI": 2,
    }


def test_single_provider_selection_preserves_all_run_records(monkeypatch):
    for provider, accessions in (
        ("ENA", ["ERR1", "ERR2"]),
        ("NCBI", ["SRR1", "SRR2"]),
    ):
        client = SequenceRepositoryClient()
        records = [
            {"run_accession": accession, "source_database": provider}
            for accession in accessions
        ]
        monkeypatch.setattr(
            client,
            "search_ena",
            lambda *_args, records=records: records if provider == "ENA" else [],
        )
        monkeypatch.setattr(
            client,
            "search_ncbi",
            lambda *_args, records=records: records if provider == "NCBI" else [],
        )
        result = client.search(
            {"organism": {}, "search": {"sources": [provider], "max_results": 2}},
            [562],
        )
        assert {row["run_accession"] for row in result} == set(accessions)


def test_ena_and_ncbi_pagination_stop_at_the_configured_cap():
    class EnaSession:
        headers = {}

        def __init__(self):
            self.limits = []

        def get(self, _url, params, timeout, **_kwargs):
            self.limits.append(params["limit"])
            lines = ["run_accession\tsample_accession\tstudy_accession\n"]
            lines.extend(f"ERR{i}\t\t\n" for i in range(1, 4))
            return Response("".join(lines))

    ena_session = EnaSession()
    ena = SequenceRepositoryClient(session=ena_session)
    ena.ena_page_size = 2
    ena_records = ena.search(
        {"organism": {}, "search": {"sources": ["ENA"], "max_results": 3}}, [562]
    )
    assert len(ena_records) == 3
    assert ena_session.limits == [3]
    assert ena.last_search_stats["provider_pages_requested"]["ENA"] == 1

    class NcbiSession:
        headers = {}

        def __init__(self):
            self.offsets = []

        def get(self, url, params, timeout):
            if url.endswith("esearch.fcgi"):
                return Response(
                    "<eSearchResult><Count>5</Count><WebEnv>env</WebEnv>"
                    "<QueryKey>1</QueryKey></eSearchResult>"
                )
            if params.get("rettype") == "runinfo":
                offset = int(params["retstart"])
                self.offsets.append(offset)
                return _runinfo([f"SRR{index}" for index in range(offset + 1, offset + int(params["retmax"]) + 1)])
            accessions = params["id"].split(",")
            packages = "".join(
                f'<EXPERIMENT_PACKAGE><RUN_SET><RUN accession="{accession}"/>'
                "</RUN_SET></EXPERIMENT_PACKAGE>"
                for accession in accessions
            )
            return Response(f"<EXPERIMENT_PACKAGE_SET>{packages}</EXPERIMENT_PACKAGE_SET>")

    ncbi_session = NcbiSession()
    ncbi = SequenceRepositoryClient(session=ncbi_session)
    ncbi.ncbi_page_size = 2
    ncbi_records = ncbi.search(
        {"organism": {}, "search": {"sources": ["NCBI"], "max_results": 3}}, [562]
    )
    assert len(ncbi_records) == 3
    assert ncbi_session.offsets == [0, 2]
    assert ncbi.last_search_stats["provider_pages_requested"]["NCBI"] == 2


def test_exhaustive_ena_streams_all_results_into_checkpoint_chunks(tmp_path):
    class Session:
        headers = {}

        def __init__(self):
            self.limits = []

        def get(self, _url, params, timeout, **_kwargs):
            self.limits.append(int(params["limit"]))
            lines = ["run_accession\tsample_accession\tstudy_accession\n"]
            lines.extend(f"ERR{i}\t\t\n" for i in range(1, 6))
            return Response("".join(lines))

    session = Session()
    client = SequenceRepositoryClient(session=session)
    client.ena_page_size = 2
    database = RunDatabase(tmp_path / "runs.sqlite")
    config = {
        "organism": {},
        "search": {
            "sources": ["ENA"],
            "discovery_mode": "exhaustive",
            "max_results": 2,
        },
        "geography": {},
    }

    records = client.search(
        config, [562], database=database, search_id="ena-exhaustive"
    )

    assert [row["run_accession"] for row in records] == [
        "ERR1", "ERR2", "ERR3", "ERR4", "ERR5"
    ]
    assert session.limits == [0]
    assert client.last_search_stats["provider_pages_requested"]["ENA"] == 1
    assert client.last_search_stats["discovery_mode"] == "exhaustive"
    assert client.last_search_stats["provider_reported_totals"]["ENA"] is None
    assert client.last_search_stats["provider_records_retrieved"]["ENA"] == 5
    assert client.last_search_stats["provider_exhaustion_confirmed"]["ENA"] is True
    assert database.get_discovery_search("ena-exhaustive")["status"] == "COMPLETE"


def test_exhaustive_ncbi_pagination_matches_reported_total(tmp_path):
    class Session:
        headers = {}

        def __init__(self):
            self.offsets = []

        def get(self, url, params, timeout):
            if url.endswith("esearch.fcgi"):
                return Response(
                    "<eSearchResult><Count>5</Count><WebEnv>env</WebEnv>"
                    "<QueryKey>1</QueryKey></eSearchResult>"
                )
            if params.get("rettype") == "runinfo":
                offset = int(params["retstart"])
                self.offsets.append(offset)
                end = min(offset + int(params["retmax"]), 5)
                return _runinfo(
                    [f"SRR{i}" for i in range(offset + 1, end + 1)]
                )
            packages = "".join(
                f'<EXPERIMENT_PACKAGE><RUN_SET><RUN accession="{accession}"/>'
                "</RUN_SET></EXPERIMENT_PACKAGE>"
                for accession in params["id"].split(",")
            )
            return Response(f"<EXPERIMENT_PACKAGE_SET>{packages}</EXPERIMENT_PACKAGE_SET>")

    session = Session()
    client = SequenceRepositoryClient(session=session)
    client.ncbi_page_size = 2
    database = RunDatabase(tmp_path / "runs.sqlite")
    records = client.search(
        {
            "organism": {},
            "search": {
                "sources": ["NCBI"],
                "discovery_mode": "exhaustive",
                "max_results": None,
            },
            "geography": {},
        },
        [562],
        database=database,
        search_id="ncbi-exhaustive",
    )

    assert len(records) == 5
    assert session.offsets == [0, 2, 4]
    assert client.last_search_stats["provider_reported_totals"]["NCBI"] == 5
    assert client.last_search_stats["provider_total_discrepancies"]["NCBI"] == 0
    assert client.last_search_stats["provider_exhaustion_confirmed"]["NCBI"] is True
    assert database.get_discovery_search("ncbi-exhaustive")["status"] == "COMPLETE"


def test_ncbi_short_page_is_committed_before_requesting_next_offset(
    monkeypatch, tmp_path
):
    client = SequenceRepositoryClient(retries=2)
    client.ncbi_page_size = 2
    monkeypatch.setattr("pipeline.modules.discovery.time.sleep", lambda *_args: None)
    requested_pages = []

    def short_page(url, params):
        if url.endswith("esearch.fcgi"):
            return Response(
                "<eSearchResult><Count>3</Count><WebEnv>env</WebEnv>"
                "<QueryKey>1</QueryKey></eSearchResult>"
            )
        if params.get("rettype") == "runinfo":
            offset = int(params["retstart"])
            page_size = int(params["retmax"])
            requested_pages.append((offset, page_size))
            if offset == 0 and page_size == 2:
                return _runinfo([f"SRR{offset + 1}"])
            return _runinfo(
                [
                    f"SRR{index}"
                    for index in range(
                        offset + 1, offset + page_size + 1
                    )
                ]
            )
        raise AssertionError("enrichment must not run for an incomplete page")

    client._get = short_page
    client.enrich_ncbi_records = lambda records, batch_size: records
    database = RunDatabase(tmp_path / "runs.sqlite")
    records = client.search(
        {
            "organism": {},
            "search": {"sources": ["NCBI"], "max_results": None},
            "geography": {},
        },
        [562],
        database=database,
        search_id="ncbi-short-page",
    )

    assert [record["run_accession"] for record in records] == [
        "SRR1",
        "SRR2",
        "SRR3",
    ]
    assert requested_pages == [(0, 2), (1, 2)]
    state = database.get_discovery_search("ncbi-short-page")
    assert state["status"] == "COMPLETE"
    assert state["providers"]["NCBI"]["status"] == "COMPLETE"
    assert state["providers"]["NCBI"]["cursor"]["retstart"] == 3
    assert state["providers"]["NCBI"]["records_retrieved"] == 3
    assert state["providers"]["NCBI"]["search_params"]["effective_page_size"] == 2


def test_ncbi_short_large_page_advances_by_returned_row_count():
    client = SequenceRepositoryClient(retries=2)
    client.ncbi_page_size = 500
    requested_pages = []

    def short_then_complete_page(url, params):
        if url.endswith("esearch.fcgi"):
            return Response(
                "<eSearchResult><Count>502</Count><WebEnv>env</WebEnv>"
                "<QueryKey>1</QueryKey></eSearchResult>"
            )
        if params.get("rettype") == "runinfo":
            offset = int(params["retstart"])
            page_size = int(params["retmax"])
            requested_pages.append((offset, page_size))
            returned_size = 499 if page_size == 500 else page_size
            return _runinfo(
                [
                    f"SRR{index}"
                    for index in range(offset + 1, offset + returned_size + 1)
                ]
            )
        raise AssertionError("Enrichment was replaced by the test stub")

    client._get = short_then_complete_page
    client.enrich_ncbi_records = lambda records, batch_size: records

    records = client.search(
        {
            "organism": {},
            "search": {
                "sources": ["NCBI"],
                "discovery_mode": "exhaustive",
                "max_results": None,
            },
            "geography": {},
        },
        [562],
    )

    assert len(records) == 502
    assert len({record["run_accession"] for record in records}) == 502
    assert requested_pages == [(0, 500), (499, 3)]
    assert client.last_search_stats["provider_records_retrieved"]["NCBI"] == 502
    assert client.last_search_stats["provider_exhaustion_confirmed"]["NCBI"] is True


def test_ncbi_accepts_more_rows_than_retmax_without_skipping_runs(tmp_path):
    client = SequenceRepositoryClient()
    client.ncbi_page_size = 2
    requested_pages = []

    def overdelivering_page(url, params):
        if url.endswith("esearch.fcgi"):
            return Response(
                "<eSearchResult><Count>5</Count><WebEnv>env</WebEnv>"
                "<QueryKey>1</QueryKey></eSearchResult>"
            )
        if params.get("rettype") == "runinfo":
            offset = int(params["retstart"])
            requested_pages.append((offset, int(params["retmax"])))
            if offset == 0:
                return _runinfo(["SRR1", "SRR2", "SRR3", "SRR4"])
            return _runinfo(["SRR5"])
        raise AssertionError("Enrichment was replaced by the test stub")

    client._get = overdelivering_page
    client.enrich_ncbi_records = lambda records, batch_size: records
    database = RunDatabase(tmp_path / "runs.sqlite")
    records = client.search(
        {
            "organism": {},
            "search": {
                "sources": ["NCBI"],
                "discovery_mode": "exhaustive",
                "max_results": None,
            },
            "geography": {},
        },
        [562],
        database=database,
        search_id="ncbi-overdelivery",
    )

    assert requested_pages == [(0, 2), (4, 1)]
    assert {record["run_accession"] for record in records} == {
        f"SRR{index}" for index in range(1, 6)
    }
    assert len(records) == 5
    assert len(database.get_discovery_records("ncbi-overdelivery", "NCBI")) == 5
    assert database.get_discovery_search("ncbi-overdelivery")["status"] == (
        "COMPLETE"
    )


def test_ncbi_refuses_completion_when_unique_accessions_do_not_match_total():
    client = SequenceRepositoryClient()

    def duplicate_rows(url, params):
        if url.endswith("esearch.fcgi"):
            return Response(
                "<eSearchResult><Count>2</Count><WebEnv>env</WebEnv>"
                "<QueryKey>1</QueryKey></eSearchResult>"
            )
        if params.get("rettype") == "runinfo":
            return _runinfo(["SRR1", "SRR1"])
        raise AssertionError("Enrichment was replaced by the test stub")

    client._get = duplicate_rows
    client.enrich_ncbi_records = lambda records, batch_size: records

    with pytest.raises(
        ProviderResponseIncomplete,
        match="returned 1 unique run accessions for a requested total of 2",
    ):
        client.search(
            {
                "organism": {},
                "search": {"sources": ["NCBI"], "max_results": None},
                "geography": {},
            },
            [562],
        )


def test_provider_rate_limit_uses_retry_after(monkeypatch):
    class RateLimitedResponse:
        status_code = 429
        headers = {"Retry-After": "3"}

        def raise_for_status(self):
            raise requests.HTTPError("rate limited", response=self)

    class SuccessResponse:
        headers = {}
        text = "ok"

        def raise_for_status(self):
            return None

    class Session:
        headers = {}

        def __init__(self):
            self.responses = [RateLimitedResponse(), SuccessResponse()]

        def get(self, *_args, **_kwargs):
            return self.responses.pop(0)

    waits = []
    now = [100.0]

    def fake_sleep(seconds):
        waits.append(seconds)
        now[0] += seconds

    monkeypatch.setattr("pipeline.modules.discovery.time.monotonic", lambda: now[0])
    monkeypatch.setattr("pipeline.modules.discovery.time.sleep", fake_sleep)
    client = SequenceRepositoryClient(session=Session(), retries=2)
    response = client._get(ENA_URL + "/search", {"result": "read_run"})

    assert response.text == "ok"
    assert waits == [3.0]


def test_cli_exhaustive_override_clears_profile_result_cap():
    args = pipeline_module._parser().parse_args(["search", "--exhaustive"])
    config = {
        "organism": {},
        "search": {"max_results": 1000, "discovery_mode": "bounded"},
        "geography": {},
        "output": {},
        "download": {},
    }

    pipeline_module._apply_cli_overrides(config, args)

    assert config["search"]["discovery_mode"] == "exhaustive"
    assert config["search"]["max_results"] is None


def test_cli_exhaustive_cannot_be_combined_with_max_results():
    args = pipeline_module._parser().parse_args(
        ["search", "--exhaustive", "--max-results", "10"]
    )
    config = {
        "organism": {},
        "search": {},
        "geography": {},
        "output": {},
        "download": {},
    }

    try:
        pipeline_module._apply_cli_overrides(config, args)
    except ValueError as exc:
        assert "--exhaustive cannot be combined" in str(exc)
    else:
        raise AssertionError("contradictory discovery limits must be rejected")


def test_download_batching_never_submits_more_than_the_configured_batch_size(
    tmp_path,
):
    class Manager:
        def __init__(self):
            self.batch_sizes = []

        def download_all(self, records):
            self.batch_sizes.append(len(records))
            return [{"run_accession": row["run_accession"]} for row in records]

    manager = Manager()
    logger = pipeline_module.logging.getLogger("test-download-batches")
    records = [{"run_accession": f"SRR{i}"} for i in range(7)]

    results = pipeline_module._download_in_batches(
        manager, records, 3, tmp_path, logger
    )

    assert manager.batch_sizes == [3, 3, 1]
    assert len(results) == 7


def test_storage_estimate_reports_unknown_sizes():
    estimate, unknown = pipeline_module._estimated_download_bytes(
        [
            {"fastq_bytes": "100;200"},
            {"run_accession": "SRR_UNKNOWN"},
        ]
    )

    assert estimate == 300
    assert unknown == 1


def test_interrupted_provider_search_does_not_return_a_partial_snapshot(monkeypatch):
    client = SequenceRepositoryClient()

    def interrupted(*_args):
        raise RuntimeError("simulated network interruption")

    monkeypatch.setattr(client, "search_ena", interrupted)

    try:
        client.search(
            {"organism": {}, "search": {"sources": ["ENA"], "max_results": 2}},
            [562],
        )
    except RuntimeError as error:
        assert str(error) == "simulated network interruption"
    else:
        raise AssertionError("interrupted discovery must not return partial results")


def test_malformed_enrichment_record_remains_in_returned_results(monkeypatch):
    client = SequenceRepositoryClient()

    def broken_xml(_url, _params):
        return Response("<broken")

    monkeypatch.setattr(client, "_get", broken_xml)
    record = {"run_accession": "SRR_BAD", "source_database": "NCBI"}

    result = client.enrich_ncbi_records([record])

    assert result == [record]
    assert record["run_accession"] == "SRR_BAD"
    assert record["metadata_status"] == "METADATA_RETRIEVAL_FAILED"
    assert "Malformed NCBI SRA XML" in record["metadata_error"]

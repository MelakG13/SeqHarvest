import sqlite3
from concurrent.futures import ThreadPoolExecutor

import pytest
import requests

from pipeline.modules.database import RunDatabase
from pipeline.modules.discovery import (
    EUTILS_URL,
    ENA_URL,
    ProviderResponseIncomplete,
    SequenceRepositoryClient,
)
from pipeline import pipeline as pipeline_module
from pipeline.pipeline import _parser, _run_saved_command


class Response:
    def __init__(self, text):
        self.text = text
        self.content = text.encode()

    def raise_for_status(self):
        return None


def _ena_page(accessions):
    rows = ["run_accession\tsample_accession\tstudy_accession\n"]
    rows.extend(f"{accession}\t\t\n" for accession in accessions)
    return Response("".join(rows))


def _ncbi_page(accessions):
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


def _ncbi_xml(accessions):
    packages = "".join(
        f'<EXPERIMENT_PACKAGE><RUN_SET><RUN accession="{accession}" />'
        "</RUN_SET></EXPERIMENT_PACKAGE>"
        for accession in accessions
    )
    return Response(f"<EXPERIMENT_PACKAGE_SET>{packages}</EXPERIMENT_PACKAGE_SET>")


def _config(sources, max_results=4):
    return {
        "organism": {},
        "search": {
            "sources": sources,
            "library_strategy": "WGS",
            "max_results": max_results,
        },
        "geography": {},
    }


def test_ena_interruption_restarts_stream_and_skips_committed_records(
    tmp_path,
):
    database = RunDatabase(tmp_path / "runs.sqlite")
    client = SequenceRepositoryClient()
    client.ena_page_size = 2
    requested = []
    initial_enrichment = []

    def enrich_initial(records):
        initial_enrichment.append(
            [record["run_accession"] for record in records]
        )
        return records

    client.enrich_ena_records = enrich_initial

    class InterruptedResponse:
        headers = {}

        def raise_for_status(self):
            return None

        def iter_lines(self, decode_unicode=True):
            yield "run_accession\tsample_accession\tstudy_accession"
            yield "ERR1\t\t"
            yield "ERR2\t\t"
            raise RuntimeError("interrupted during page two")

    def first_get(url, params, **_kwargs):
        assert url.startswith(ENA_URL)
        requested.append(params)
        assert "offset" not in params
        return InterruptedResponse()

    client._get = first_get
    with pytest.raises(RuntimeError, match="page two"):
        client.search(
            _config(["ENA"]),
            [562],
            database=database,
            search_id="ena-resume",
        )

    state = database.get_discovery_search("ena-resume")
    assert state["status"] == "INTERRUPTED"
    checkpoint = state["providers"]["ENA"]
    assert checkpoint["cursor"]["record_offset"] == 2
    assert checkpoint["cursor"]["resume_strategy"] == "restart_query"
    assert checkpoint["last_successful_page"] == 0
    assert checkpoint["records_retrieved"] == 2
    assert len(database.get_discovery_records("ena-resume", "ENA")) == 2
    assert initial_enrichment == [["ERR1", "ERR2"]]

    resumed_params = []
    resumed_enrichment = []

    def resume_get(_url, params, **_kwargs):
        resumed_params.append(params)
        assert "offset" not in params
        return _ena_page(["ERR1", "ERR2", "ERR3", "ERR4"])

    resumed_client = SequenceRepositoryClient()
    resumed_client.ena_page_size = 2
    resumed_client._get = resume_get

    def enrich_resumed(records):
        resumed_enrichment.append(
            [record["run_accession"] for record in records]
        )
        return records

    resumed_client.enrich_ena_records = enrich_resumed
    result = resumed_client.search(
        _config(["ENA"]),
        [562],
        database=database,
        search_id="ena-resume",
        resume=True,
    )

    assert len(requested) == 1
    assert len(resumed_params) == 1
    assert resumed_enrichment == [["ERR3", "ERR4"]]
    assert {row["run_accession"] for row in result} == {
        "ERR1",
        "ERR2",
        "ERR3",
        "ERR4",
    }
    assert database.get_discovery_search("ena-resume")["status"] == (
        "INCOMPLETE_LIMIT_REACHED"
    )
    assert len(database.get_discovery_records("ena-resume", "ENA")) == 4


def test_ncbi_interruption_resumes_saved_history_and_avoids_duplicate_rows(tmp_path):
    database = RunDatabase(tmp_path / "runs.sqlite")
    client = SequenceRepositoryClient()
    client.ncbi_page_size = 2
    runinfo_offsets = []

    def first_get(url, params):
        if url.endswith("esearch.fcgi"):
            return Response(
                "<eSearchResult><Count>4</Count><WebEnv>env-1</WebEnv>"
                "<QueryKey>7</QueryKey></eSearchResult>"
            )
        if params.get("rettype") == "runinfo":
            offset = int(params["retstart"])
            runinfo_offsets.append(offset)
            if offset == 0:
                return _ncbi_page(["SRR1", "SRR2"])
            raise RuntimeError("interrupted during second RunInfo page")
        return _ncbi_xml(params["id"].split(","))

    client._get = first_get
    with pytest.raises(RuntimeError, match="second RunInfo"):
        client.search(
            _config(["NCBI"]),
            [562],
            database=database,
            search_id="ncbi-resume",
        )

    state = database.get_discovery_search("ncbi-resume")
    checkpoint = state["providers"]["NCBI"]
    assert state["status"] == "INTERRUPTED"
    assert checkpoint["cursor"]["retstart"] == 2
    assert checkpoint["search_params"]["web_env"] == "env-1"
    assert checkpoint["last_successful_page"] == 0
    assert checkpoint["records_retrieved"] == 2

    resumed_offsets = []

    def resume_get(url, params):
        if url.endswith("esearch.fcgi"):
            raise AssertionError("saved NCBI history should be used first")
        if params.get("rettype") == "runinfo":
            offset = int(params["retstart"])
            resumed_offsets.append(offset)
            return _ncbi_page(["SRR3", "SRR4"])
        return _ncbi_xml(params["id"].split(","))

    resumed_client = SequenceRepositoryClient()
    resumed_client.ncbi_page_size = 2
    resumed_client._get = resume_get
    records = resumed_client.search(
        _config(["NCBI"]),
        [562],
        database=database,
        search_id="ncbi-resume",
        resume=True,
    )

    assert runinfo_offsets == [0, 2]
    assert resumed_offsets == [2]
    assert len(records) == 4
    assert len({row["run_accession"] for row in records}) == 4
    assert len(database.get_discovery_records("ncbi-resume", "NCBI")) == 4
    assert database.get_discovery_search("ncbi-resume")["status"] == "COMPLETE"

    repeated = SequenceRepositoryClient()
    repeated._get = lambda *_args, **_kwargs: (_ for _ in ()).throw(
        AssertionError("completed providers must not be queried again")
    )
    repeated_records = repeated.search(
        _config(["NCBI"]),
        [562],
        database=database,
        search_id="ncbi-resume",
        resume=True,
    )
    assert len(repeated_records) == 4
    assert len(database.get_discovery_records("ncbi-resume", "NCBI")) == 4


def test_ncbi_short_page_is_checkpointed_and_resume_starts_after_it(tmp_path):
    database = RunDatabase(tmp_path / "runs.sqlite")
    client = SequenceRepositoryClient(retries=2)
    client.ncbi_page_size = 4
    requested_pages = []

    def initial_get(url, params):
        if url.endswith("esearch.fcgi"):
            return Response(
                "<eSearchResult><Count>8</Count><WebEnv>env</WebEnv>"
                "<QueryKey>1</QueryKey></eSearchResult>"
            )
        if params.get("rettype") == "runinfo":
            offset = int(params["retstart"])
            page_size = int(params["retmax"])
            requested_pages.append((offset, page_size))
            if offset == 7:
                raise RuntimeError("interrupted after short page")
            returned_size = 3 if offset == 4 and page_size == 4 else page_size
            return _ncbi_page(
                [
                    f"SRR{index}"
                    for index in range(
                        offset + 1, offset + returned_size + 1
                    )
                ]
            )
        return _ncbi_xml(params["id"].split(","))

    client._get = initial_get
    client.enrich_ncbi_records = lambda records, batch_size: records
    with pytest.raises(RuntimeError, match="after short page"):
        client.search(
            _config(["NCBI"], max_results=None),
            [562],
            database=database,
            search_id="ncbi-adaptive-resume",
        )

    checkpoint = database.get_discovery_search(
        "ncbi-adaptive-resume"
    )["providers"]["NCBI"]
    assert checkpoint["status"] == "INTERRUPTED"
    assert checkpoint["cursor"]["retstart"] == 7
    assert checkpoint["records_retrieved"] == 7
    assert checkpoint["search_params"]["effective_page_size"] == 4

    resumed_pages = []

    def resume_get(_url, params):
        offset = int(params["retstart"])
        page_size = int(params["retmax"])
        resumed_pages.append((offset, page_size))
        return _ncbi_page([f"SRR{offset + 1}"])

    resumed = SequenceRepositoryClient()
    resumed.ncbi_page_size = 4
    resumed._get = resume_get
    resumed.enrich_ncbi_records = lambda records, batch_size: records
    records = resumed.search(
        _config(["NCBI"], max_results=None),
        [562],
        database=database,
        search_id="ncbi-adaptive-resume",
        resume=True,
    )

    assert requested_pages == [(0, 4), (4, 4), (7, 1)]
    assert resumed_pages == [(7, 1)]
    assert {record["run_accession"] for record in records} == {
        f"SRR{index}" for index in range(1, 9)
    }
    assert len(database.get_discovery_records("ncbi-adaptive-resume", "NCBI")) == 8
    assert database.get_discovery_search("ncbi-adaptive-resume")["status"] == (
        "COMPLETE"
    )


def test_ncbi_resume_rewinds_past_empty_checkpoint_pages(tmp_path):
    database = RunDatabase(tmp_path / "runs.sqlite")
    database.create_discovery_search(
        "ncbi-empty-pages",
        "key",
        _config(["NCBI"], max_results=None),
        ["NCBI"],
    )
    database.update_discovery_provider_checkpoint(
        "ncbi-empty-pages",
        "NCBI",
        {
            "query": "txid562[Organism:exp] AND \"WGS\"[Strategy]",
            "count": 2,
            "web_env": "env",
            "query_key": "1",
            "effective_page_size": 1,
        },
        {"retstart": 1},
    )
    database.save_discovery_page(
        "ncbi-empty-pages",
        "NCBI",
        [{"run_accession": "SRR1", "source_database": "NCBI"}],
        {
            "query": "txid562[Organism:exp] AND \"WGS\"[Strategy]",
            "count": 2,
            "web_env": "env",
            "query_key": "1",
            "effective_page_size": 1,
        },
        {"retstart": 1},
        0,
    )
    with sqlite3.connect(database.path) as connection:
        connection.execute(
            """INSERT INTO discovery_provider_pages(
                   search_id, provider, page_number, record_count, cursor_json
               ) VALUES ('ncbi-empty-pages', 'NCBI', 1, 0, '{"retstart": 9}')"""
        )
        connection.execute(
            """UPDATE discovery_provider_checkpoints
               SET cursor_json='{"retstart": 9}', last_successful_page=1,
                   status='INTERRUPTED'
               WHERE search_id='ncbi-empty-pages' AND provider='NCBI'"""
        )

    requested_offsets = []

    def resume_get(_url, params):
        assert not _url.endswith("esearch.fcgi")
        requested_offsets.append(int(params["retstart"]))
        return _ncbi_page(["SRR2"])

    client = SequenceRepositoryClient()
    client.ncbi_page_size = 1
    client._get = resume_get
    client.enrich_ncbi_records = lambda records, batch_size: records
    records = client.search(
        _config(["NCBI"], max_results=None),
        [562],
        database=database,
        search_id="ncbi-empty-pages",
        resume=True,
    )

    assert requested_offsets == [1]
    assert {record["run_accession"] for record in records} == {"SRR1", "SRR2"}
    checkpoint = database.get_discovery_search("ncbi-empty-pages")["providers"][
        "NCBI"
    ]
    assert checkpoint["records_retrieved"] == 2
    assert checkpoint["cursor"]["retstart"] == 2
    assert database.get_discovery_search("ncbi-empty-pages")["status"] == (
        "COMPLETE"
    )


@pytest.mark.parametrize(
    ("body", "reason"),
    [
        ("Run,Experiment,BioSample\n", "the response contains no run rows"),
        ("<html>temporary provider error</html>", "the Run column is missing"),
        ("Run,Experiment\n,broken\n", "one or more rows have no Run accession"),
    ],
)
def test_ncbi_invalid_http200_page_preserves_nonzero_checkpoint_and_logs_evidence(
    tmp_path, monkeypatch, caplog, body, reason
):
    database = RunDatabase(tmp_path / "runs.sqlite")
    search_id = "ncbi-invalid-http200"
    query = "txid562[Organism:exp] AND \"WGS\"[Strategy]"
    database.create_discovery_search(
        search_id, "key", _config(["NCBI"], max_results=None), ["NCBI"]
    )
    saved_params = {
        "query": query,
        "count": 3,
        "web_env": "saved-env",
        "query_key": "1",
        "effective_page_size": 2,
    }
    database.update_discovery_provider_checkpoint(
        search_id, "NCBI", saved_params, {"retstart": 1}
    )
    database.save_discovery_page(
        search_id,
        "NCBI",
        [{"run_accession": "SRR1", "source_database": "NCBI"}],
        saved_params,
        {"retstart": 1},
        0,
    )
    database.set_discovery_provider_status(
        search_id, "NCBI", "INCOMPLETE", "previous page failure"
    )
    calls = []

    class HttpResponse(Response):
        status_code = 200
        headers = {
            "Content-Type": "text/csv",
            "Content-Length": str(len(body.encode())),
        }

    def fetch(url, params):
        calls.append((url, dict(params)))
        if url.endswith("esearch.fcgi"):
            pytest.fail("A valid-HTTP response must not trigger history refresh")
        return HttpResponse(body)

    client = SequenceRepositoryClient(retries=2)
    client.ncbi_page_size = 2
    client._get = fetch
    monkeypatch.setattr("pipeline.modules.discovery.time.sleep", lambda *_args: None)

    with pytest.raises(ProviderResponseIncomplete, match=reason):
        client.search(
            _config(["NCBI"], max_results=None),
            [562],
            database=database,
            search_id=search_id,
            resume=True,
        )

    assert len(calls) == 2
    assert all(call[1]["WebEnv"] == "saved-env" for call in calls)
    assert all(call[1]["retstart"] == 1 for call in calls)
    state = database.get_discovery_search(search_id)
    checkpoint = state["providers"]["NCBI"]
    assert state["status"] == "INCOMPLETE"
    assert checkpoint["cursor"]["retstart"] == 1
    assert checkpoint["search_params"]["web_env"] == "saved-env"
    assert checkpoint["records_retrieved"] == 1
    assert len(database.get_discovery_records(search_id, "NCBI")) == 1
    assert reason in caplog.text
    assert "HTTP 200" in caplog.text
    assert "Content-Type='text/csv'" in caplog.text
    assert "retmax=2" in caplog.text
    assert "body_prefix=" in caplog.text


def test_ncbi_empty_single_row_page_retries_wider_without_refreshing_history(
    tmp_path, monkeypatch
):
    database = RunDatabase(tmp_path / "runs.sqlite")
    search_id = "ncbi-empty-single-row-page"
    saved_params = {
        "query": "txid562[Organism:exp] AND \"WGS\"[Strategy]",
        "count": 3,
        "web_env": "saved-env",
        "query_key": "1",
        "effective_page_size": 1,
    }
    database.create_discovery_search(
        search_id, "key", _config(["NCBI"], max_results=None), ["NCBI"]
    )
    database.update_discovery_provider_checkpoint(
        search_id, "NCBI", saved_params, {"retstart": 1}
    )
    database.save_discovery_page(
        search_id,
        "NCBI",
        [{"run_accession": "SRR1", "source_database": "NCBI"}],
        saved_params,
        {"retstart": 1},
        0,
    )
    database.set_discovery_provider_status(
        search_id, "NCBI", "INCOMPLETE", "interrupted at nonzero offset"
    )
    requested = []
    empty_response = "Run,Experiment,BioSample\n"

    class HttpResponse(Response):
        status_code = 200
        headers = {"Content-Type": "text/csv", "Content-Length": "25"}

    def fetch(url, params):
        if url.endswith("esearch.fcgi"):
            pytest.fail("A valid-HTTP empty page is not evidence of expired history")
        requested.append((int(params["retstart"]), int(params["retmax"])))
        if params["retstart"] == 1 and params["retmax"] == 1:
            return HttpResponse(empty_response)
        if params["retstart"] == 1:
            return _ncbi_page(["SRR2"])
        return _ncbi_page(["SRR3"])

    client = SequenceRepositoryClient(retries=2)
    client.ncbi_page_size = 2
    client._get = fetch
    client.enrich_ncbi_records = lambda records, batch_size: records
    monkeypatch.setattr("pipeline.modules.discovery.time.sleep", lambda *_args: None)

    records = client.search(
        _config(["NCBI"], max_results=None),
        [562],
        database=database,
        search_id=search_id,
        resume=True,
    )

    assert requested == [(1, 1), (1, 2), (2, 1)]
    assert {record["run_accession"] for record in records} == {
        "SRR1",
        "SRR2",
        "SRR3",
    }
    checkpoint = database.get_discovery_search(search_id)["providers"]["NCBI"]
    assert checkpoint["cursor"]["retstart"] == 3
    assert checkpoint["search_params"]["web_env"] == "saved-env"
    assert checkpoint["search_params"]["effective_page_size"] == 2
    assert database.get_discovery_search(search_id)["status"] == "COMPLETE"


def test_ncbi_expired_history_recreates_session_at_saved_offset(tmp_path):
    database = RunDatabase(tmp_path / "runs.sqlite")
    client = SequenceRepositoryClient()
    client.ncbi_page_size = 1

    def initial_get(url, params):
        if url.endswith("esearch.fcgi"):
            return Response(
                "<eSearchResult><Count>2</Count><WebEnv>expired</WebEnv>"
                "<QueryKey>1</QueryKey></eSearchResult>"
            )
        if params.get("rettype") == "runinfo":
            if params["retstart"] == 0:
                return _ncbi_page(["SRR1"])
            raise RuntimeError("interrupted after page one")
        return _ncbi_xml(params["id"].split(","))

    client._get = initial_get
    with pytest.raises(RuntimeError, match="interrupted after page one"):
        client.search(
            _config(["NCBI"], max_results=None),
            [562],
            database=database,
            search_id="expired-history",
        )

    resumed_calls = []
    enriched_accessions = []

    def resumed_get(url, params):
        if url.endswith("esearch.fcgi"):
            resumed_calls.append(("esearch", ""))
            return Response(
                "<eSearchResult><Count>2</Count><WebEnv>fresh</WebEnv>"
                "<QueryKey>2</QueryKey></eSearchResult>"
            )
        if params.get("rettype") == "runinfo":
            resumed_calls.append(
                ("runinfo", params["WebEnv"], int(params["retstart"]))
            )
            if params["WebEnv"] == "expired":
                raise requests.HTTPError("NCBI history expired")
            if params["retstart"] == 0:
                return _ncbi_page(["SRR1"])
            assert params["retstart"] == 1
            return _ncbi_page(["SRR2"])
        return _ncbi_xml(params["id"].split(","))

    resumed = SequenceRepositoryClient()
    resumed.ncbi_page_size = 1
    resumed._get = resumed_get
    resumed.enrich_ncbi_records = lambda records, batch_size: (
        enriched_accessions.extend(
            record["run_accession"] for record in records
        )
        or records
    )
    records = resumed.search(
        _config(["NCBI"], max_results=None),
        [562],
        database=database,
        search_id="expired-history",
        resume=True,
    )

    assert [row["run_accession"] for row in records] == ["SRR1", "SRR2"]
    assert resumed_calls == [
        ("runinfo", "expired", 1),
        ("esearch", ""),
        ("runinfo", "fresh", 0),
        ("runinfo", "fresh", 1),
    ]
    assert enriched_accessions == ["SRR2"]
    assert len(database.get_discovery_records("expired-history", "NCBI")) == 2
    checkpoint = database.get_discovery_search("expired-history")["providers"][
        "NCBI"
    ]
    # The refreshed attempt replays SRR1, so its own counters are 2.
    # The shared discovery cache still retains both unique accessions.
    assert checkpoint["records_retrieved"] == 2
    assert checkpoint["records_processed"] == 2
    assert database.get_discovery_search("expired-history")["status"] == "COMPLETE"


def test_combined_resume_skips_completed_provider_and_keeps_source_attribution(
    tmp_path,
):
    database = RunDatabase(tmp_path / "runs.sqlite")
    client = SequenceRepositoryClient()
    client.ena_page_size = 2
    client.ncbi_page_size = 1
    calls = {"ena": 0, "ncbi_runinfo": 0}

    def initial_get(url, params):
        if url.startswith(ENA_URL):
            calls["ena"] += 1
            return _ena_page(["ERR1"])
        if url.endswith("esearch.fcgi"):
            return Response(
                "<eSearchResult><Count>2</Count><WebEnv>env</WebEnv>"
                "<QueryKey>1</QueryKey></eSearchResult>"
            )
        if params.get("rettype") == "runinfo":
            calls["ncbi_runinfo"] += 1
            if calls["ncbi_runinfo"] == 1:
                return _ncbi_page(["ERR1"])
            raise RuntimeError("interrupt after first NCBI page")
        return _ncbi_xml(params["id"].split(","))

    client._get = initial_get
    with pytest.raises(RuntimeError, match="first NCBI"):
        client.search(
            _config(["ENA", "NCBI"], max_results=None),
            [562],
            database=database,
            search_id="combined-resume",
        )
    assert database.get_discovery_search("combined-resume")["providers"]["ENA"][
        "status"
    ] == "COMPLETE"

    def resume_get(url, params):
        if url.startswith(ENA_URL):
            raise AssertionError("completed ENA provider should be skipped")
        if params.get("rettype") == "runinfo":
            return _ncbi_page(["SRR2"])
        return _ncbi_xml(params["id"].split(","))

    resumed = SequenceRepositoryClient()
    resumed._get = resume_get
    records = resumed.search(
        _config(["ENA", "NCBI"], max_results=None),
        [562],
        database=database,
        search_id="combined-resume",
        resume=True,
    )

    assert calls["ena"] == 1
    assert [row["run_accession"] for row in records] == ["ERR1", "SRR2"]
    assert records[0]["source_database"] == "BOTH"
    assert database.get_discovery_search("combined-resume")["status"] == "COMPLETE"
    assert resumed.last_search_stats["selection_strategy"] == (
        "deterministic_provider_interleaving"
    )


def test_ncbi_enrichment_interruption_retries_uncommitted_page_after_restart(tmp_path):
    database = RunDatabase(tmp_path / "runs.sqlite")
    client = SequenceRepositoryClient()
    client.ncbi_page_size = 1
    metadata_requests = 0

    def first_get(url, params):
        nonlocal metadata_requests
        if url.endswith("esearch.fcgi"):
            return Response(
                "<eSearchResult><Count>1</Count><WebEnv>env</WebEnv>"
                "<QueryKey>1</QueryKey></eSearchResult>"
            )
        if params.get("rettype") == "runinfo":
            return _ncbi_page(["SRR1"])
        metadata_requests += 1
        raise RuntimeError("interrupted during enrichment")

    client._get = first_get
    with pytest.raises(RuntimeError, match="during enrichment"):
        client.search(
            _config(["NCBI"], max_results=None),
            [562],
            database=database,
            search_id="enrichment-resume",
        )

    checkpoint = database.get_discovery_search("enrichment-resume")["providers"][
        "NCBI"
    ]
    assert checkpoint["cursor"]["retstart"] == 0
    assert checkpoint["records_retrieved"] == 0
    assert database.get_discovery_records("enrichment-resume", "NCBI") == []

    def resumed_get(url, params):
        if url.endswith("esearch.fcgi"):
            raise AssertionError("persisted query history is still available")
        if params.get("rettype") == "runinfo":
            assert params["retstart"] == 0
            return _ncbi_page(["SRR1"])
        return _ncbi_xml(params["id"].split(","))

    resumed = SequenceRepositoryClient()
    resumed.ncbi_page_size = 1
    resumed._get = resumed_get
    records = resumed.search(
        _config(["NCBI"], max_results=None),
        [562],
        database=database,
        search_id="enrichment-resume",
        resume=True,
    )
    assert len(records) == 1
    assert records[0]["run_accession"] == "SRR1"
    assert database.get_discovery_search("enrichment-resume")["status"] == "COMPLETE"


def test_discovery_page_insert_and_checkpoint_roll_back_together(tmp_path):
    database = RunDatabase(tmp_path / "runs.sqlite")
    database.create_discovery_search("rollback", "key", {}, ["ENA"])
    with sqlite3.connect(database.path) as connection:
        connection.execute(
            """CREATE TRIGGER reject_discovery_record
               BEFORE INSERT ON discovery_records
               BEGIN SELECT RAISE(ABORT, 'simulated database failure'); END"""
        )

    with pytest.raises(sqlite3.IntegrityError, match="simulated database failure"):
        database.save_discovery_page(
            "rollback",
            "ENA",
            [{"run_accession": "ERR1"}],
            {"query": "q"},
            {"offset": 1},
            0,
        )

    state = database.get_discovery_search("rollback")
    assert state["providers"]["ENA"]["records_retrieved"] == 0
    assert state["providers"]["ENA"]["last_successful_page"] == -1
    assert database.get_discovery_records("rollback", "ENA") == []
    with sqlite3.connect(database.path) as connection:
        assert connection.execute("select count(*) from runs").fetchone()[0] == 0


def test_empty_provider_page_cannot_advance_discovery_checkpoint(tmp_path):
    database = RunDatabase(tmp_path / "runs.sqlite")
    database.create_discovery_search("reject-empty-page", "key", {}, ["NCBI"])

    with pytest.raises(ValueError, match="Cannot checkpoint an empty NCBI"):
        database.save_discovery_page(
            "reject-empty-page",
            "NCBI",
            [{"run_accession": ""}],
            {"query": "q"},
            {"retstart": 10},
            0,
        )

    provider = database.get_discovery_search("reject-empty-page")["providers"][
        "NCBI"
    ]
    assert provider["records_retrieved"] == 0
    assert provider["last_successful_page"] == -1
    assert provider["cursor"] == {}
    with sqlite3.connect(database.path) as connection:
        assert connection.execute(
            "SELECT count(*) FROM discovery_provider_pages"
        ).fetchone()[0] == 0


def test_provider_page_counts_retrieved_rows_and_replays_idempotently(tmp_path):
    database = RunDatabase(tmp_path / "runs.sqlite")
    database.create_discovery_search("page-counts", "key", {}, ["ENA"])
    page_records = [
        {"run_accession": "ERR1", "source_database": "ENA"},
        {"run_accession": "ERR1", "source_database": "ENA"},
    ]

    for _ in range(2):
        database.save_discovery_page(
            "page-counts",
            "ENA",
            page_records,
            {"query": "q"},
            {"offset": 2},
            0,
        )

    checkpoint = database.get_discovery_search("page-counts")["providers"]["ENA"]
    assert checkpoint["records_retrieved"] == 2
    assert checkpoint["records_processed"] == 1
    assert len(database.get_discovery_records("page-counts", "ENA")) == 1


def test_search_reconciles_sqlite_records_without_loading_provider_payload_list(
    monkeypatch, tmp_path
):
    database = RunDatabase(tmp_path / "runs.sqlite")
    client = SequenceRepositoryClient()
    client.ena_page_size = 4
    client._get = lambda *_args, **_kwargs: _ena_page(["ERR1", "ERR2"])

    def reject_full_materialization(*_args, **_kwargs):
        raise AssertionError("full provider record list should not be loaded")

    monkeypatch.setattr(database, "get_discovery_records", reject_full_materialization)
    records = client.search(
        _config(["ENA"]),
        [562],
        database=database,
        search_id="stream-reconcile",
    )

    assert [row["run_accession"] for row in records] == ["ERR1", "ERR2"]
    assert all(row["source_database"] == "ENA" for row in records)
    assert database.get_discovery_record_counts("stream-reconcile") == {
        "provider_records": 2,
        "unique_runs": 2,
        "ena_unique_runs": 2,
        "ncbi_unique_runs": 0,
    }


def test_legacy_database_initializes_discovery_tables_and_migration(tmp_path):
    database_path = tmp_path / "legacy.sqlite"
    with sqlite3.connect(database_path) as connection:
        connection.executescript(
            """CREATE TABLE runs (
                   run_accession TEXT PRIMARY KEY,
                   metadata_json TEXT NOT NULL,
                   updated_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
               );
               CREATE TABLE downloads (
                   run_accession TEXT PRIMARY KEY,
                   status TEXT NOT NULL,
                   paths_json TEXT NOT NULL DEFAULT '[]',
                   error TEXT NOT NULL DEFAULT '',
                   updated_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
               );"""
        )

    database = RunDatabase(database_path)
    with sqlite3.connect(database_path) as connection:
        download_columns = {
            row[1] for row in connection.execute("PRAGMA table_info(downloads)")
        }
        tables = {
            row[0]
            for row in connection.execute(
                "SELECT name FROM sqlite_master WHERE type='table'"
            )
        }
        assert "checksums_json" in download_columns
        assert {
            "discovery_searches",
            "discovery_provider_checkpoints",
            "discovery_records",
        }.issubset(tables)
        assert connection.execute("PRAGMA integrity_check").fetchone()[0] == "ok"
        assert connection.execute("PRAGMA foreign_key_check").fetchall() == []
    assert database.get_discovery_record_counts("missing")["unique_runs"] == 0


def test_concurrent_discovery_page_commits_do_not_lose_records(tmp_path):
    database = RunDatabase(tmp_path / "runs.sqlite")
    for search_id in ("parallel-a", "parallel-b"):
        database.create_discovery_search(
            search_id, search_id, {}, ["ENA"]
        )

    def save_page(search_id, accession):
        database.save_discovery_page(
            search_id,
            "ENA",
            [{"run_accession": accession, "source_database": "ENA"}],
            {"query": search_id},
            {"offset": 1},
            0,
        )

    with ThreadPoolExecutor(max_workers=2) as executor:
        futures = [
            executor.submit(save_page, "parallel-a", "ERR_A"),
            executor.submit(save_page, "parallel-b", "ERR_B"),
        ]
        for future in futures:
            future.result()

    assert database.get_discovery_record_counts("parallel-a")["unique_runs"] == 1
    assert database.get_discovery_record_counts("parallel-b")["unique_runs"] == 1


def test_cli_resume_routes_interrupted_discovery_to_original_query(
    monkeypatch, tmp_path
):
    database = RunDatabase(tmp_path / "database" / "runs.sqlite")
    original_config = _config(["ENA"])
    original_config.update(
        {
            "ncbi": {"email": "", "api_key": ""},
            "download": {},
            "output": {"base_dir": str(tmp_path)},
            "filters": {},
        }
    )
    database.create_discovery_search(
        "cli-resume", "cache-key", original_config, ["ENA"]
    )
    database.set_discovery_provider_status(
        "cli-resume", "ENA", "INTERRUPTED", "mock interruption"
    )
    calls = []

    def fake_run_pipeline(config, args, resume_discovery_id=None):
        calls.append((config, args.command, resume_discovery_id))
        return 0

    monkeypatch.setattr(pipeline_module, "run_pipeline", fake_run_pipeline)
    args = _parser().parse_args(
        [
            "resume",
            "--search-id",
            "cli-resume",
            "--output-dir",
            str(tmp_path),
        ]
    )

    assert _run_saved_command({"output": {"base_dir": str(tmp_path)}}, args) == 0
    assert calls[0][0]["search"]["sources"] == ["ENA"]
    assert calls[0][1:] == ("resume", "cli-resume")


def test_ncbi_unable_to_obtain_query_is_recognized_as_history_error():
    from pipeline.modules.discovery import _is_ncbi_history_error

    message = (
        "NCBI RunInfo response is invalid: HTTP 200, "
        "Content-Type='text/xml', "
        "body='<ERROR>Unable to obtain query #1</ERROR>'"
    )
    assert _is_ncbi_history_error(message)
    assert _is_ncbi_history_error("Unable to retrieve query #1")
    assert not _is_ncbi_history_error("Unrelated XML parsing failure")



def test_ensure_active_discovery_attempt_migrates_legacy_history(tmp_path):
    database = RunDatabase(tmp_path / "legacy-migration.sqlite")
    search_id = "legacy-ncbi-migration"
    query = 'txid470[Organism:exp] AND "WGS"[Strategy]'
    params = {
        "query": query,
        "count": 3,
        "web_env": "legacy-env",
        "query_key": "1",
        "effective_page_size": 1,
    }

    database.create_discovery_search(
        search_id, "legacy-key", _config(["NCBI"], max_results=None), ["NCBI"]
    )
    database.update_discovery_provider_checkpoint(
        search_id, "NCBI", params, {"retstart": 1}
    )
    database.save_discovery_page(
        search_id,
        "NCBI",
        [{"run_accession": "SRR_LEGACY_1", "source_database": "NCBI"}],
        params,
        {"retstart": 1},
        0,
    )
    database.set_discovery_provider_status(
        search_id, "NCBI", "INCOMPLETE", "legacy interrupted checkpoint"
    )

    # Simulate a legacy checkpoint that advanced beyond its last nonempty page.
    with sqlite3.connect(database.path) as connection:
        connection.execute(
            """INSERT INTO discovery_provider_pages(
                   search_id, provider, page_number, record_count, cursor_json
               ) VALUES (?, 'NCBI', 1, 0, ?)""",
            (search_id, '{"retstart": 9}'),
        )
        connection.execute(
            """UPDATE discovery_provider_checkpoints
               SET cursor_json=?, last_successful_page=1,
                   records_retrieved=1, records_processed=1
               WHERE search_id=? AND provider='NCBI'""",
            ('{"retstart": 9}', search_id),
        )

    before_records = database.get_discovery_records(search_id, "NCBI")
    assert len(before_records) == 1

    attempt_id = database.ensure_active_discovery_attempt(search_id, "NCBI")

    assert attempt_id
    assert database.ensure_active_discovery_attempt(search_id, "NCBI") == attempt_id

    checkpoint = database.get_discovery_search(search_id)["providers"]["NCBI"]
    assert checkpoint["active_attempt_id"] == attempt_id
    assert checkpoint["cursor"] == {"retstart": 9}
    assert checkpoint["last_successful_page"] == 1
    assert checkpoint["records_retrieved"] == 1
    assert checkpoint["records_processed"] == 1
    assert checkpoint["search_params"]["web_env"] == "legacy-env"

    attempt = database.get_active_discovery_attempt(search_id, "NCBI")
    assert attempt["attempt_id"] == attempt_id
    assert attempt["attempt_number"] == 1
    assert attempt["search_params"]["query"] == query

    counts = database.get_active_attempt_counts(search_id, "NCBI")
    assert counts == {
        "records_retrieved": 1,
        "records_processed": 1,
        "last_successful_page": 1,
    }

    with sqlite3.connect(database.path) as connection:
        migrated_pages = connection.execute(
            """SELECT page_number, record_count, cursor_json
               FROM discovery_attempt_pages
               WHERE attempt_id=? ORDER BY page_number""",
            (attempt_id,),
        ).fetchall()
        migrated_records = connection.execute(
            """SELECT run_accession FROM discovery_attempt_records
               WHERE attempt_id=?""",
            (attempt_id,),
        ).fetchall()
        original_pages = connection.execute(
            """SELECT page_number, record_count
               FROM discovery_provider_pages
               WHERE search_id=? AND provider='NCBI'
               ORDER BY page_number""",
            (search_id,),
        ).fetchall()
        integrity = connection.execute("PRAGMA integrity_check").fetchone()[0]

    assert migrated_pages == [
        (0, 1, '{"retstart": 1}'),
        (1, 0, '{"retstart": 9}'),
    ]
    assert migrated_records == [("SRR_LEGACY_1",)]
    assert original_pages == [(0, 1), (1, 0)]
    assert integrity == "ok"

    # The shared historical record store must remain unchanged.
    assert database.get_discovery_records(search_id, "NCBI") == before_records


def test_ncbi_attempt_finished_at_tracks_running_and_terminal_transitions(
    tmp_path,
):
    database = RunDatabase(tmp_path / "attempt-lifecycle.sqlite")
    search_id = "ncbi-attempt-lifecycle"
    params = {
        "query": 'txid470[Organism:exp] AND "WGS"[Strategy]',
        "count": 2,
        "web_env": "lifecycle-env",
        "query_key": "1",
        "effective_page_size": 1,
    }

    database.create_discovery_search(
        search_id,
        "lifecycle-key",
        _config(["NCBI"], max_results=None),
        ["NCBI"],
    )

    attempt_id = database.start_discovery_attempt(
        search_id, "NCBI", params
    )

    def get_attempt_state():
        with sqlite3.connect(database.path) as connection:
            row = connection.execute(
                """SELECT status, finished_at
                   FROM discovery_provider_attempts
                   WHERE attempt_id=?""",
                (attempt_id,),
            ).fetchone()
        assert row is not None
        return row

    # A terminal status must record completion.
    database.set_discovery_provider_status(
        search_id, "NCBI", "INCOMPLETE", "simulated interruption"
    )
    status, finished_at = get_attempt_state()
    assert status == "INCOMPLETE"
    assert finished_at is not None

    # Resuming the attempt must clear its previous completion timestamp.
    database.set_discovery_provider_status(
        search_id, "NCBI", "RUNNING"
    )
    status, finished_at = get_attempt_state()
    assert status == "RUNNING"
    assert finished_at is None

    # A newly committed page must also leave the attempt actively running.
    database.set_discovery_provider_status(
        search_id, "NCBI", "INCOMPLETE", "second interruption"
    )
    assert get_attempt_state()[1] is not None

    database.save_ncbi_discovery_attempt_page(
        search_id,
        attempt_id,
        [{"run_accession": "SRR_LIFECYCLE", "source_database": "NCBI"}],
        params,
        {"retstart": 1},
        0,
    )
    status, finished_at = get_attempt_state()
    assert status == "RUNNING"
    assert finished_at is None

    # Completing the attempt must set the timestamp again.
    database.set_discovery_provider_status(
        search_id, "NCBI", "COMPLETE"
    )
    status, finished_at = get_attempt_state()
    assert status == "COMPLETE"
    assert finished_at is not None

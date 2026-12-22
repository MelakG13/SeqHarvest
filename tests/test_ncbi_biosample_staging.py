import pytest
import sqlite3

from pipeline.modules.database import RunDatabase


def _active_attempt(tmp_path):
    database = RunDatabase(tmp_path / "runs.sqlite")
    database.create_discovery_search(
        "search-biosample-test",
        "biosample-cache-key",
        {"organism": "Acinetobacter baumannii"},
        ["NCBI"],
    )
    attempt_id = database.start_discovery_attempt(
        "search-biosample-test",
        "NCBI",
        {"route": "biosample_first"},
    )
    return database, attempt_id


def test_biosample_batch_persists_records_and_cursor_atomically(tmp_path):
    database, attempt_id = _active_attempt(tmp_path)

    params = {
        "route": "biosample_first",
        "biosample_count": 159,
    }
    cursor = {
        "stage": "biosample_search",
        "retstart": 20,
        "batch_size": 20,
    }
    biosamples = [
        {
            "biosample_uid": "62852966",
            "biosample_accession": "SAMEA122028727",
            "metadata": {"organism": "Acinetobacter baumannii"},
        },
        {
            "biosample_uid": "62852848",
            "biosample_accession": "SAMEA122028723",
            "metadata": {"country": "Ethiopia"},
        },
    ]

    database.save_ncbi_biosample_batch(
        "search-biosample-test",
        attempt_id,
        biosamples,
        params,
        cursor,
    )

    saved = database.get_ncbi_biosamples(attempt_id)
    checkpoint = database.get_discovery_search(
        "search-biosample-test"
    )["providers"]["NCBI"]

    assert len(saved) == 2
    assert saved[0]["biosample_uid"] == "62852848"
    assert saved[1]["biosample_accession"] == "SAMEA122028727"
    assert checkpoint["cursor"] == cursor
    assert checkpoint["search_params"]["biosample_count"] == 159

    # BioSamples must not be counted as SRA runs.
    assert checkpoint["records_retrieved"] == 0
    assert checkpoint["records_processed"] == 0


def test_biosample_run_links_support_multiple_runs_and_are_idempotent(
    tmp_path,
):
    database, attempt_id = _active_attempt(tmp_path)

    database.save_ncbi_biosample_batch(
        "search-biosample-test",
        attempt_id,
        [
            {
                "biosample_uid": "62852966",
                "biosample_accession": "SAMEA122028727",
            }
        ],
        {"route": "biosample_first"},
        {"stage": "biosample_search", "retstart": 1},
    )

    links = [
        {
            "biosample_uid": "62852966",
            "sra_uid": "70001",
            "run_accession": "ERR16915067",
        },
        {
            "biosample_uid": "62852966",
            "sra_uid": "70002",
            "run_accession": "ERR16915070",
        },
    ]
    params = {
        "route": "biosample_first",
        "biosample_count": 1,
    }
    cursor = {
        "stage": "biosample_linking",
        "link_batch": 1,
    }

    database.save_ncbi_biosample_run_links(
        "search-biosample-test",
        attempt_id,
        links,
        params,
        cursor,
    )

    # Replaying the same batch must not create duplicate mappings.
    database.save_ncbi_biosample_run_links(
        "search-biosample-test",
        attempt_id,
        links,
        params,
        cursor,
    )

    saved = database.get_ncbi_biosample_run_links(attempt_id)

    assert len(saved) == 2
    assert {row["run_accession"] for row in saved} == {
        "ERR16915067",
        "ERR16915070",
    }

    checkpoint = database.get_discovery_search(
        "search-biosample-test"
    )["providers"]["NCBI"]
    assert checkpoint["cursor"] == cursor
    assert checkpoint["records_retrieved"] == 0


def test_failed_run_link_batch_rolls_back_links_and_cursor(tmp_path):
    database, attempt_id = _active_attempt(tmp_path)

    initial_cursor = {
        "stage": "biosample_search",
        "retstart": 20,
    }
    database.save_ncbi_biosample_batch(
        "search-biosample-test",
        attempt_id,
        [
            {
                "biosample_uid": "62852966",
                "biosample_accession": "SAMEA122028727",
            }
        ],
        {"route": "biosample_first"},
        initial_cursor,
    )

    with pytest.raises(sqlite3.IntegrityError):
        database.save_ncbi_biosample_run_links(
            "search-biosample-test",
            attempt_id,
            [
                {
                    "biosample_uid": "DOES_NOT_EXIST",
                    "sra_uid": "99999",
                    "run_accession": "ERR99999999",
                }
            ],
            {"route": "biosample_first"},
            {"stage": "biosample_linking", "link_batch": 1},
        )

    assert database.get_ncbi_biosample_run_links(attempt_id) == []

    checkpoint = database.get_discovery_search(
        "search-biosample-test"
    )["providers"]["NCBI"]
    assert checkpoint["cursor"] == initial_cursor


def test_superseded_attempt_cannot_save_biosamples_or_links(tmp_path):
    database, old_attempt = _active_attempt(tmp_path)

    database.save_ncbi_biosample_batch(
        "search-biosample-test",
        old_attempt,
        [
            {
                "biosample_uid": "62852966",
                "biosample_accession": "SAMEA122028727",
            }
        ],
        {"route": "biosample_first"},
        {"stage": "biosample_search", "retstart": 1},
    )

    new_attempt = database.start_discovery_attempt(
        "search-biosample-test",
        "NCBI",
        {"route": "biosample_first", "retry": 1},
    )
    assert new_attempt != old_attempt

    with pytest.raises(RuntimeError, match="superseded"):
        database.save_ncbi_biosample_batch(
            "search-biosample-test",
            old_attempt,
            [
                {
                    "biosample_uid": "99999",
                    "biosample_accession": "SAMN99999",
                }
            ],
            {"route": "biosample_first"},
            {"stage": "biosample_search", "retstart": 2},
        )

    with pytest.raises(RuntimeError, match="superseded"):
        database.save_ncbi_biosample_run_links(
            "search-biosample-test",
            old_attempt,
            [
                {
                    "biosample_uid": "62852966",
                    "sra_uid": "70001",
                    "run_accession": "ERR16915067",
                }
            ],
            {"route": "biosample_first"},
            {"stage": "biosample_linking", "link_batch": 1},
        )

    assert [
        row["biosample_uid"]
        for row in database.get_ncbi_biosamples(old_attempt)
    ] == ["62852966"]
    assert database.get_ncbi_biosamples(new_attempt) == []


def test_empty_biosample_batches_are_rejected(tmp_path):
    database, attempt_id = _active_attempt(tmp_path)

    with pytest.raises(ValueError, match="empty BioSample"):
        database.save_ncbi_biosample_batch(
            "search-biosample-test",
            attempt_id,
            [],
            {},
            {"stage": "biosample_search"},
        )

    with pytest.raises(ValueError, match="empty BioSample/SRA"):
        database.save_ncbi_biosample_run_links(
            "search-biosample-test",
            attempt_id,
            [],
            {},
            {"stage": "biosample_linking"},
        )


def test_sra_uid_batch_persists_records_and_cursor_atomically(tmp_path):
    database, attempt_id = _active_attempt(tmp_path)

    params = {"route": "biosample_first", "sra_uid_count": 159}
    cursor = {"stage": "sra_uid_discovery", "offset": 40}
    uids = [
        {"sra_uid": "70001", "metadata": {"source": "biosample_elink"}},
        {
            "sra_uid": "70002",
            "biosample_uid": "62852966",
            "metadata": {"source": "biosample_elink"},
        },
    ]

    database.save_ncbi_sra_uid_batch(
        "search-biosample-test", attempt_id, uids, params, cursor
    )

    saved = database.get_ncbi_sra_uids(attempt_id)
    checkpoint = database.get_discovery_search(
        "search-biosample-test"
    )["providers"]["NCBI"]

    assert len(saved) == 2
    assert saved[0]["sra_uid"] == "70001"
    assert saved[0]["biosample_uid"] is None
    assert saved[1]["biosample_uid"] == "62852966"
    assert checkpoint["cursor"] == cursor
    assert checkpoint["search_params"]["sra_uid_count"] == 159
    assert checkpoint["records_retrieved"] == 0
    assert checkpoint["records_processed"] == 0


def test_sra_uid_batch_is_idempotent_and_updates_metadata(tmp_path):
    database, attempt_id = _active_attempt(tmp_path)

    database.save_ncbi_sra_uid_batch(
        "search-biosample-test",
        attempt_id,
        [{"sra_uid": "70001", "metadata": {"source": "initial"}}],
        {"route": "biosample_first"},
        {"stage": "sra_uid_discovery", "offset": 20},
    )

    database.save_ncbi_sra_uid_batch(
        "search-biosample-test",
        attempt_id,
        [
            {
                "sra_uid": "70001",
                "biosample_uid": "62852966",
                "status": "LINKED",
                "metadata": {"source": "replayed", "verified": True},
            }
        ],
        {"route": "biosample_first"},
        {"stage": "sra_uid_discovery", "offset": 40},
    )

    saved = database.get_ncbi_sra_uids(attempt_id)
    assert len(saved) == 1
    assert saved[0]["biosample_uid"] == "62852966"
    assert saved[0]["status"] == "LINKED"
    assert saved[0]["metadata"]["verified"] is True

    checkpoint = database.get_discovery_search(
        "search-biosample-test"
    )["providers"]["NCBI"]
    assert checkpoint["cursor"]["offset"] == 40


def test_failed_sra_uid_batch_rolls_back_uids_and_cursor(tmp_path):
    database, attempt_id = _active_attempt(tmp_path)

    initial_cursor = {"stage": "biosample_search", "retstart": 20}
    database.save_ncbi_biosample_batch(
        "search-biosample-test",
        attempt_id,
        [{
            "biosample_uid": "62852966",
            "biosample_accession": "SAMEA122028727",
        }],
        {"route": "biosample_first"},
        initial_cursor,
    )

    with database._connect() as connection:
        connection.execute("""
            CREATE TRIGGER fail_sra_uid_insert
            BEFORE INSERT ON ncbi_sra_uids
            BEGIN
                SELECT RAISE(ABORT, 'forced SRA UID insert failure');
            END
        """)

    with pytest.raises(sqlite3.IntegrityError, match="forced SRA UID"):
        database.save_ncbi_sra_uid_batch(
            "search-biosample-test",
            attempt_id,
            [{"sra_uid": "70001"}],
            {"route": "biosample_first"},
            {"stage": "sra_uid_discovery", "offset": 20},
        )

    assert database.get_ncbi_sra_uids(attempt_id) == []
    checkpoint = database.get_discovery_search(
        "search-biosample-test"
    )["providers"]["NCBI"]
    assert checkpoint["cursor"] == initial_cursor


def test_superseded_attempt_cannot_save_sra_uids(tmp_path):
    database, old_attempt = _active_attempt(tmp_path)

    database.save_ncbi_sra_uid_batch(
        "search-biosample-test",
        old_attempt,
        [{"sra_uid": "70001"}],
        {"route": "biosample_first"},
        {"stage": "sra_uid_discovery", "offset": 1},
    )

    new_attempt = database.start_discovery_attempt(
        "search-biosample-test",
        "NCBI",
        {"route": "biosample_first", "retry": 1},
    )
    assert new_attempt != old_attempt

    with pytest.raises(RuntimeError, match="superseded"):
        database.save_ncbi_sra_uid_batch(
            "search-biosample-test",
            old_attempt,
            [{"sra_uid": "70002"}],
            {"route": "biosample_first"},
            {"stage": "sra_uid_discovery", "offset": 2},
        )

    assert [
        row["sra_uid"]
        for row in database.get_ncbi_sra_uids(old_attempt)
    ] == ["70001"]
    assert database.get_ncbi_sra_uids(new_attempt) == []


def test_empty_sra_uid_batches_are_rejected(tmp_path):
    database, attempt_id = _active_attempt(tmp_path)

    with pytest.raises(ValueError, match="empty SRA UID"):
        database.save_ncbi_sra_uid_batch(
            "search-biosample-test",
            attempt_id,
            [],
            {},
            {"stage": "sra_uid_discovery"},
        )


def test_sra_uid_upsert_preserves_existing_biosample_association(tmp_path):
    database, attempt_id = _active_attempt(tmp_path)

    database.save_ncbi_sra_uid_batch(
        "search-biosample-test",
        attempt_id,
        [{
            "sra_uid": "70001",
            "biosample_uid": "62852966",
            "status": "LINKED",
            "metadata": {"source": "biosample_elink"},
        }],
        {"route": "biosample_first"},
        {"stage": "sra_fetch", "pending_sra_uids": ["70001"]},
    )

    # Updating the UID status must not erase its existing BioSample link.
    database.save_ncbi_sra_uid_batch(
        "search-biosample-test",
        attempt_id,
        [{
            "sra_uid": "70001",
            "status": "FETCHED_NO_MATCHING_RUNS",
            "metadata": {"source": "biosample_elink"},
        }],
        {"route": "biosample_first"},
        {"stage": "sra_fetch", "pending_sra_uids": []},
    )

    saved = database.get_ncbi_sra_uids(attempt_id)

    assert len(saved) == 1
    assert saved[0]["biosample_uid"] == "62852966"
    assert saved[0]["status"] == "FETCHED_NO_MATCHING_RUNS"

from datetime import date

from pipeline.modules.database import RunDatabase
from pipeline.pipeline import (
    _parser,
    _relative_date_start,
    _run_saved_command,
    filter_records,
)


def _record(accession: str, **dates):
    return {
        "run_accession": accession,
        "country": "Kenya",
        "library_strategy": "WGS",
        **dates,
    }


def test_date_filters_use_the_selected_metadata_field_only():
    records = [
        _record(
            "SRR1",
            collection_date="2020-03",
            submission_date="2024-01-15",
            release_date="2018",
            last_update_date="2023-06",
        ),
        _record(
            "SRR2",
            collection_date="2017",
            submission_date="2018",
            release_date="2024-02",
            last_update_date="2019",
        ),
    ]

    checks = [
        ("collection", "collection_date", ["SRR1"]),
        ("submission", "submission_date", ["SRR1"]),
        ("release", "release_date", ["SRR2"]),
        ("update", "last_update_date", ["SRR1"]),
    ]
    for field, _metadata_field, expected in checks:
        result = filter_records(
            records,
            {
                "search": {},
                "filters": {f"{field}_date_from": "2020-01-01"},
            },
        )
        assert [row["run_accession"] for row in result] == expected


def test_missing_date_policy_is_explicit():
    records = [_record("SRR1", collection_date="")]
    settings = {
        "search": {},
        "filters": {"collection_date_from": "2020-01-01"},
    }

    assert filter_records(records, settings) == []
    settings["date_filter"] = {"missing": "include"}
    assert filter_records(records, settings)[0]["run_accession"] == "SRR1"


def test_cli_date_arguments_and_subcommands_parse():
    args = _parser().parse_args(
        [
            "search",
            "--organism",
            "Example species",
            "--date-field",
            "release",
            "--start-date",
            "2020-01-01",
            "--end-date",
            "2022-12-31",
            "--missing-date",
            "include",
        ]
    )

    assert args.command == "search"
    assert args.date_field == "release"
    assert args.start_date == "2020-01-01"
    assert args.missing_date == "include"


def test_relative_date_intervals_validate_and_resolve():
    resolved = date.fromisoformat(_relative_date_start("30d"))
    assert (date.today() - resolved).days in {29, 30, 31}

    try:
        _relative_date_start("0d")
    except ValueError as exc:
        assert "positive" in str(exc)
    else:
        raise AssertionError("zero-length date range should be rejected")


def test_search_history_round_trips_included_and_excluded_records(tmp_path):
    database = RunDatabase(tmp_path / "runs.sqlite")
    included = [_record("SRR1", organism="Example species")]
    excluded = [
        _record(
            "SRR2",
            organism="Example species",
            search_exclusion_reason="missing_platform_metadata",
        )
    ]
    query = {"filters": {"collection_date_from": "2020-01-01"}}

    search_id = database.save_search(query, included, excluded)
    saved = database.get_search(search_id)

    assert saved is not None
    assert saved["query"] == query
    assert saved["records"] == included
    assert saved["excluded"] == excluded
    assert database.list_searches()[0]["search_id"] == search_id


def test_distinct_runs_sharing_biosample_are_flagged_not_merged(tmp_path):
    database = RunDatabase(tmp_path / "runs.sqlite")
    database.upsert_runs(
        [
            {
                "run_accession": "ERR1",
                "biosample_accession": "SAME_SAMPLE",
                "source_database": "BOTH",
            },
            {
                "run_accession": "SRR2",
                "biosample_accession": "SAME_SAMPLE",
                "source_database": "NCBI",
            },
        ]
    )

    duplicates = database.get_potential_duplicates()

    assert duplicates == [
        {
            "accession_a": "ERR1",
            "accession_b": "SRR2",
            "biosample_accession": "SAME_SAMPLE",
        }
    ]


def test_saved_search_preview_command_uses_persisted_snapshot(tmp_path, capsys):
    database = RunDatabase(tmp_path / "database" / "runs.sqlite")
    search_id = database.save_search(
        {"organism": {"taxids": [562]}},
        [_record("SRR1", organism="Example species")],
    )
    args = _parser().parse_args(["preview", "--search-id", search_id])

    assert _run_saved_command({"output": {"base_dir": str(tmp_path)}}, args) == 0
    output = capsys.readouterr().out
    assert search_id in output
    assert "SRR1" in output

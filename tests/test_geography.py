from pathlib import Path

import pytest

pytest.importorskip("country_converter")

from pipeline.modules.geography import (
    countries_for_continent,
    filter_by_geography,
    iter_records_by_geography,
    load_publication_evidence,
    resolve_sample_location,
)


def test_uses_structured_collection_country_not_submitter_affiliation():
    record = {
        "geo_loc_name": "Ethiopia: Oromia",
        "center_name": "Sequencing Center, Germany",
    }

    location = resolve_sample_location(record)

    assert location.country == "Ethiopia"
    assert location.continent == "Africa"
    assert location.source_field == "geo_loc_name"


@pytest.mark.parametrize(
    ("country", "continent"),
    [
        ("Kenya", "Africa"),
        ("Japan", "Asia"),
        ("Germany", "Europe"),
        ("Canada", "North America"),
        ("Brazil", "South America"),
        ("Australia", "Oceania"),
        ("Antarctica", "Antarctica"),
    ],
)
def test_continent_mapping_distinguishes_all_continents(country, continent):
    location = resolve_sample_location({"country": country})

    assert location.country == country
    assert location.continent == continent


def test_missing_collection_location_is_not_guessed():
    records = [
        {
            "run_accession": "ERR123",
            "center_name": "Ethiopian Institute of Public Health",
        }
    ]

    result = filter_by_geography(records)

    assert result[0]["country"] == "Unknown_Country"
    assert result[0]["continent"] == ""


def test_country_and_continent_filters_are_independent():
    records = [
        {"run_accession": "1", "country": "Kenya"},
        {"run_accession": "2", "country": "Germany"},
    ]

    result = filter_by_geography(records, continent="Africa", countries=["Kenya"])

    assert [row["run_accession"] for row in result] == ["1"]


@pytest.mark.parametrize(
    ("record", "country", "continent", "source_field"),
    [
        (
            {"geo_loc_name": "United States: California, Sacramento"},
            "United States",
            "North America",
            "geo_loc_name",
        ),
        (
            {"collection_country": "Côte d'Ivoire"},
            "Côte d'Ivoire",
            "Africa",
            "collection_country",
        ),
        (
            {"country": "Korea, Republic of"},
            "South Korea",
            "Asia",
            "country",
        ),
        (
            {"geographic_location": "New Zealand"},
            "New Zealand",
            "Oceania",
            "geographic_location",
        ),
    ],
)
def test_normalizes_collection_location_formats(
    record, country, continent, source_field
):
    location = resolve_sample_location(record)

    assert location.country == country
    assert location.continent == continent
    assert location.source_field == source_field


def test_unknown_primary_location_falls_back_to_structured_country():
    location = resolve_sample_location(
        {"geo_loc_name": "Unknown: some site", "country": "Kenya"}
    )

    assert location.country == "Kenya"
    assert location.source_field == "country"


def test_all_country_filter_preserves_unknown_rows_without_geographic_filter():
    records = [{"run_accession": "1"}, {"run_accession": "2", "country": "Kenya"}]

    result = filter_by_geography(records)

    assert [row["country"] for row in result] == ["Unknown_Country", "Kenya"]


def test_africa_filter_uses_maintained_continent_country_mapping():
    countries = countries_for_continent("Africa")

    assert len(countries) >= 54
    assert {"Ethiopia", "Kenya", "Nigeria", "South Africa"}.issubset(countries)
    assert "Germany" not in countries


def test_invalid_continent_does_not_silently_return_no_results():
    with pytest.raises(ValueError, match="Unrecognized continent"):
        filter_by_geography([{"country": "Kenya"}], continent="Africaaa")


def test_compound_country_value_is_ambiguous_and_not_split():
    location = resolve_sample_location(
        {
            "geo_loc_name": "Germany/Libya",
            "collection_country": "Germany",
        }
    )

    assert location.country is None
    assert location.continent is None
    assert location.raw == "Germany/Libya"
    assert location.source_field == "geo_loc_name"
    assert location.status == "ambiguous"


def test_unrecognized_primary_location_can_fall_back_to_sample_country():
    location = resolve_sample_location(
        {
            "geo_loc_name": "Unknown: some site",
            "collection_country": "Kenya",
        }
    )

    assert location.country == "Kenya"
    assert location.continent == "Africa"
    assert location.status == "resolved"


def test_geography_annotations_preserve_ambiguous_sample_origin():
    records = [
        {
            "run_accession": "ERR5173545",
            "geo_loc_name": "Germany/Libya",
        }
    ]

    annotated = filter_by_geography(records)

    assert annotated[0]["country"] == "Unknown_Country"
    assert annotated[0]["sample_origin_country"] == ""
    assert annotated[0]["collection_location_raw"] == "Germany/Libya"
    assert annotated[0]["geography_resolution_status"] == "ambiguous"

def test_publication_evidence_resolves_both_libya_isolates():
    evidence_file = (
        Path(__file__).parents[1] / "data" / "geography_publication_evidence.yaml"
    )
    records = [
        {
            "run_accession": "ERR5173545",
            "biosample_accession": "SAMEA7853214",
            "sample_title": "HBG-L1-1",
            "country": "Germany/Libya",
            "collection_country": "Germany/Libya",
            "bioproject_accession": "PRJEB42650",
        },
        {
            "run_accession": "ERR5173547",
            "biosample_accession": "SAMEA7853215",
            "sample_title": "HBG-L2-9",
            "country": "Germany/Libya",
            "collection_country": "Germany/Libya",
            "bioproject_accession": "PRJEB42650",
        },
    ]

    annotated = list(iter_records_by_geography(
        records, continent="Africa", publication_evidence_file=evidence_file
    ))

    assert [row["run_accession"] for row in annotated] == [
        "ERR5173545", "ERR5173547"
    ]
    for row in annotated:
        assert row["country"] == "Libya"
        assert row["sample_origin_country"] == "Libya"
        assert row["continent"] == "Africa"
        assert row["geography_resolution_status"] == "resolved"
        assert row["geography_resolution_source"] == "publication_sample_level"
        assert row["geography_publication_doi"] == "10.3390/antibiotics10030291"
        assert row["geography_publication_pmid"] == "33799540"
        assert row["geography_confidence"] == "high"
        assert row["provider_country"] == "Germany/Libya"
        assert row["collection_location_raw"] == "Germany/Libya"


def test_publication_evidence_does_not_match_by_study_accession_alone():
    evidence_file = (
        Path(__file__).parents[1] / "data" / "geography_publication_evidence.yaml"
    )
    record = {
        "run_accession": "ERR_UNRELATED",
        "biosample_accession": "SAMEA_UNRELATED",
        "sample_title": "UNRELATED-ISOLATE",
        "bioproject_accession": "PRJEB42650",
        "country": "Germany/Libya",
    }

    annotated = list(iter_records_by_geography(
        [record], publication_evidence_file=evidence_file
    ))[0]

    assert annotated["country"] == "Unknown_Country"
    assert annotated["geography_resolution_status"] == "ambiguous"
    assert annotated["geography_resolution_source"] == "provider_metadata"
    assert annotated["geography_publication_doi"] == ""


def test_publication_evidence_rejects_mismatched_sample_identifier():
    evidence_file = (
        Path(__file__).parents[1] / "data" / "geography_publication_evidence.yaml"
    )
    record = {
        "run_accession": "ERR5173545",
        "biosample_accession": "SAMEA7853214",
        "sample_title": "A-DIFFERENT-ISOLATE",
        "country": "Germany/Libya",
    }

    annotated = list(iter_records_by_geography(
        [record], publication_evidence_file=evidence_file
    ))[0]

    assert annotated["country"] == "Unknown_Country"
    assert annotated["geography_resolution_status"] == "ambiguous"
    assert annotated["geography_publication_doi"] == ""


def test_publication_evidence_can_resolve_by_exact_run_accession():
    evidence_file = (
        Path(__file__).parents[1] / "data" / "geography_publication_evidence.yaml"
    )
    record = {"run_accession": "ERR5173545", "country": "Germany/Libya"}

    location = resolve_sample_location(
        record, load_publication_evidence(evidence_file)
    )

    assert location.country == "Libya"
    assert location.continent == "Africa"
    assert location.status == "resolved"
    assert location.resolution_source == "publication_sample_level"



def test_ena_country_clause_matches_multi_word_names_exactly():
    from modules.discovery import ena_country_clause
    clause = ena_country_clause(["Kenya", "South Africa", "Burkina Faso", "Kenya"])
    assert 'country="South Africa"' in clause and 'country="Burkina Faso"' in clause     # exact: the only form ENA honours
    assert 'country="South Africa*"' not in clause and 'country="Burkina Faso*"' not in clause   # ENA returns 0 for these
    assert 'country="Kenya*"' in clause and clause.count('country="Kenya"') == 1         # single words keep the wildcard, no duplicates
    assert clause.startswith("(") and clause.endswith(")")

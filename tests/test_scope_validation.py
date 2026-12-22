"""Geographic and taxonomic scope validation (offline): continents, UN regions, countries, name normalization,
explicit missing-geography policy, species/genus/group taxon handling."""
import pytest

from modules.adapters.base import LOCAL, REMOTE, SearchQuery, passes_local_filters
from modules.adapters.schema import StandardRecord
from modules.geography import normalize_country_name, resolve_geography_selection


def sel(**geo):
    return resolve_geography_selection(geo)


def test_global_scope_has_no_restriction():
    assert sel(scope="global") is None and sel() is None and sel(countries=[]) is None


@pytest.mark.parametrize("continent,sample,minimum", [
    ("Africa", {"Kenya", "Ethiopia", "Nigeria", "South Africa"}, 50),
    ("Asia", {"India", "Japan", "Vietnam"}, 40),
    ("Europe", {"France", "Germany", "Norway"}, 40),
    ("North America", {"Canada", "Mexico"}, 20),
    ("South America", {"Brazil", "Peru"}, 10),
    ("Oceania", {"Australia", "New Zealand", "Fiji"}, 10),
])
def test_every_continent_resolves(continent, sample, minimum):
    got = set(sel(continents=[continent]))
    assert len(got) >= minimum and sample <= got, (continent, sorted(sample - got))


def test_continents_do_not_overlap_where_they_should_not():
    assert not set(sel(continents=["Africa"])) & set(sel(continents=["Europe"]))


def test_un_regions_and_unions():
    east = set(sel(regions=["Eastern Africa"]))
    assert {"Kenya", "Ethiopia", "Uganda"} <= east and "Nigeria" not in east
    assert "Vietnam" in set(sel(regions=["South-eastern Asia"]))
    assert set(sel(regions=["Eastern Africa"], countries=["France"])) == east | {"France"}
    with pytest.raises(ValueError):
        sel(regions=["Atlantis"])


@pytest.mark.parametrize("aliases,canonical", [
    (["USA", "United States of America", "US"], "United States"), (["UK", "Great Britain"], "United Kingdom"),
    (["Ivory Coast", "Côte d'Ivoire", "Cote d'Ivoire"], "Côte d'Ivoire"), (["Viet Nam", "Vietnam", "VIETNAM"], "Vietnam"),
    (["Republic of Korea", "South Korea"], "South Korea"), (["Lao PDR", "Laos"], "Laos"),
    (["Swaziland", "Eswatini"], "Eswatini"), (["Cape Verde", "Cabo Verde"], "Cabo Verde"),
    (["Russian Federation", "Russia"], "Russia"), ([" kenya ", "KENYA", "Kenya"], "Kenya"),
])
def test_country_name_normalization(aliases, canonical):
    assert {normalize_country_name(a) for a in aliases} == {canonical}


def test_single_and_multiple_countries():
    assert sel(countries=["kenya"]) == ["Kenya"]
    assert sel(countries=["Kenya", "ethiopia", "Kenya"]) == ["Ethiopia", "Kenya"]


def rec(country):
    return StandardRecord(repository="x", accession="A", data_type="genome", country=country)


def test_missing_geography_is_an_explicit_choice():
    base = {"organism": {"taxids": [1]}, "geography": {"countries": ["Kenya"]}}
    excl = SearchQuery.from_config(base)
    incl = SearchQuery.from_config({**base, "geography": {"countries": ["Kenya"], "missing": "include"}})
    assert excl.missing_geography == "exclude" and incl.missing_geography == "include"
    assert not passes_local_filters(rec(""), excl) and passes_local_filters(rec(""), incl)
    assert passes_local_filters(rec("Kenya"), incl) and not passes_local_filters(rec("France"), incl)  # a wrong country is never "missing"
    global_q = SearchQuery.from_config({"organism": {"taxids": [1]}})
    assert passes_local_filters(rec(""), global_q)                          # no geography filter: nothing excluded


def test_remote_geography_repository_reports_it_cannot_honour_missing_include():
    from modules.adapters.ncbi_virus import NcbiVirusAdapter
    q = SearchQuery.from_config({"organism": {"taxids": [2697049]}, "geography": {"countries": ["Kenya"], "missing": "include"}})
    ad = NcbiVirusAdapter()
    plan = ad.explain(q)
    assert "not satisfiable" in plan["geography"] and ad.notes


@pytest.mark.parametrize("org,expect_names,expect_taxids", [
    ({"names": ["Escherichia coli"]}, ["Escherichia coli"], []),          # species
    ({"names": ["Acinetobacter"]}, ["Acinetobacter"], []),                # genus
    ({"taxids": [10239]}, [], [10239]),                                   # taxonomic group (Viruses)
    ({"taxids": [2, 2157]}, [], [2, 2157]),                               # several groups
    ({"names": ["Klebsiella pneumoniae"], "taxids": [573]}, ["Klebsiella pneumoniae"], [573]),
])
def test_taxon_inputs_of_any_rank(org, expect_names, expect_taxids):
    q = SearchQuery.from_config({"organism": org})
    assert q.names == expect_names and q.taxids == expect_taxids and not q.all_organisms


def test_ena_country_terms_use_insdc_spellings_for_any_country():
    from modules.geography import ena_country_terms
    assert "Viet Nam" in ena_country_terms(["Vietnam"]) and "Russian Federation" in ena_country_terms(["Russia"])
    assert "USA" in ena_country_terms(["United States"]) and ena_country_terms(["Kenya"]) == ["Kenya"]


@pytest.mark.parametrize("value,last,expected", [("2022", False, "2022-01-01"), ("2022", True, "2022-12-31"),
                                                  ("2024-02", True, "2024-02-29"), ("2022-03-05", True, "2022-03-05")])
def test_ena_date_clause_expands_partial_dates(value, last, expected):
    from modules.discovery import _full_date, _ena_date_clause
    assert _full_date(value, last) == expected
    clause = _ena_date_clause({"filters": {"collection_date_from": "2022-01", "collection_date_to": "2022-12"},
                               "date_filter": {"field": "collection", "server_side": True}})
    assert clause == "(collection_date>=2022-01-01 AND collection_date<=2022-12-31)"

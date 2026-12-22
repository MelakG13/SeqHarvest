"""Country and continent normalization based on sample collection metadata."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any, Iterator

CONTINENTS = (
    "Africa",
    "Asia",
    "Europe",
    "North America",
    "South America",
    "Oceania",
    "Antarctica",
)


@dataclass(frozen=True)
class Location:
    country: str | None
    continent: str | None
    raw: str | None
    source_field: str | None
    status: str = "unresolved"
    resolution_source: str = "provider_metadata"
    publication_doi: str = ""
    publication_pmid: str = ""
    evidence_text: str = ""
    confidence: str = ""


@lru_cache(maxsize=1)
def _country_converter():
    try:
        import country_converter as coco
        import pycountry_convert
    except ImportError as exc:
        raise RuntimeError(
            "Geographic normalization requires country-converter and pycountry-convert; "
            "install dependencies with `pip install -r requirements.txt`."
        ) from exc
    return coco.CountryConverter(), pycountry_convert


@lru_cache(maxsize=1024)
def _convert_country(value: str) -> tuple[str | None, str | None]:
    # INSDC geo_loc_name values commonly use "Country: region, locality".
    candidate = value.split(":", 1)[0].strip()
    if not candidate or candidate.casefold() in {
        "unknown",
        "unknown country",
        "not provided",
        "not collected",
        "not applicable",
        "missing",
        "n/a",
        "na",
    }:
        return None, None

    converter, continent_converter = _country_converter()
    country = converter.convert(names=candidate, to="name_short", not_found=None)
    if not isinstance(country, str) or country in ("", "not found", "None"):
        return None, None

    alpha2 = converter.convert(names=country, to="ISO2", not_found=None)
    if not isinstance(alpha2, str) or alpha2 in ("", "not found", "None"):
        return None, None
    if alpha2 == "AQ":
        return country, "Antarctica"
    try:
        continent_code = continent_converter.country_alpha2_to_continent_code(alpha2)
    except (KeyError, LookupError):
        return country, None
    continent = {
        "AF": "Africa",
        "AS": "Asia",
        "EU": "Europe",
        "NA": "North America",
        "SA": "South America",
        "OC": "Oceania",
        "AQ": "Antarctica",
    }.get(continent_code)
    return country, continent


def normalize_country_name(value: str) -> str:
    country, _ = _convert_country(value)
    if not country:
        raise ValueError(f"Unrecognized country selection: {value}")
    return country


@lru_cache(maxsize=8)
def countries_for_continent(continent: str | None = None) -> list[str]:
    try:
        import pycountry
    except ImportError as exc:
        raise RuntimeError(
            "Country selection requires pycountry; install dependencies with "
            "`pip install -r requirements.txt`."
        ) from exc
    countries: set[str] = set()
    for entry in pycountry.countries:
        raw_name = getattr(entry, "common_name", entry.name)
        name, country_continent = _convert_country(raw_name)
        if name and (not continent or country_continent == continent):
            countries.add(name)
    return sorted(countries, key=str.casefold)


def _is_compound_country_value(raw: str) -> bool:
    """Identify values explicitly containing multiple recognized countries."""
    for separator in ("/", ";", "|"):
        if separator not in raw:
            continue
        parts = [part.strip() for part in raw.split(separator) if part.strip()]
        if len(parts) >= 2 and all(_convert_country(part)[0] for part in parts):
            return True
    return False


def load_publication_evidence(path: str | Path | None) -> list[dict[str, Any]]:
    """Load and validate curated sample-level publication evidence."""
    if not path:
        return []

    evidence_path = Path(path)
    if not evidence_path.is_file():
        raise FileNotFoundError(
            f"Publication geography evidence file not found: {evidence_path}"
        )

    import yaml

    with evidence_path.open(encoding="utf-8") as handle:
        document = yaml.safe_load(handle) or {}

    if not isinstance(document, dict):
        raise ValueError("Publication evidence YAML root must be a mapping.")

    entries = document.get("evidence", [])
    if not isinstance(entries, list):
        raise ValueError("Publication evidence 'evidence' must be a list.")

    for index, entry in enumerate(entries):
        if not isinstance(entry, dict):
            raise ValueError(f"Publication evidence entry {index} must be a mapping.")
        if not any(
            str(entry.get(field, "")).strip()
            for field in ("run_accession", "biosample_accession")
        ):
            raise ValueError(
                f"Publication evidence entry {index} needs a run or BioSample accession."
            )
        if not str(entry.get("country", "")).strip():
            raise ValueError(f"Publication evidence entry {index} has no country.")
        normalize_country_name(str(entry["country"]))
        publication = entry.get("publication", {})
        if not isinstance(publication, dict) or not publication.get("doi"):
            raise ValueError(
                f"Publication evidence entry {index} needs publication DOI metadata."
            )

    return entries


def _publication_evidence_matches(
    record: dict[str, Any], entry: dict[str, Any]
) -> bool:
    """Match exact run/BioSample identifiers; never match on study accession."""
    matched_primary = False

    for field in ("run_accession", "biosample_accession"):
        expected = str(entry.get(field, "")).strip()
        if not expected:
            continue

        observed = str(record.get(field, "")).strip()
        if observed:
            if observed.casefold() != expected.casefold():
                return False
            matched_primary = True

    if not matched_primary:
        return False

    expected_aliases = {
        str(value).strip().casefold()
        for value in entry.get("sample_identifiers", [])
        if str(value).strip()
    }

    if expected_aliases:
        observed_aliases = {
            str(record.get(field, "")).strip().casefold()
            for field in (
                "sample_title",
                "sample_alias",
                "sample_name",
                "isolate",
                "strain",
                "secondary_sample_accession",
            )
            if str(record.get(field, "")).strip()
        }
        if observed_aliases and not observed_aliases.intersection(expected_aliases):
            return False

    return True


def _resolve_from_publication_evidence(
    record: dict[str, Any], entries: list[dict[str, Any]]
) -> Location | None:
    matches = [
        entry for entry in entries
        if _publication_evidence_matches(record, entry)
    ]
    if not matches:
        return None

    countries = {
        normalize_country_name(str(entry["country"]))
        for entry in matches
    }

    raw = next(
        (
            str(record.get(field)).strip()
            for field in (
                "geo_loc_name",
                "collection_country",
                "country",
                "geographic_location",
                "geographic_location_name",
            )
            if record.get(field)
        ),
        None,
    )

    if len(countries) != 1:
        return Location(
            None,
            None,
            raw,
            "publication_evidence",
            "ambiguous",
            "conflicting_publication_evidence",
        )

    entry = matches[0]
    country, continent = _convert_country(str(entry["country"]))
    publication = entry.get("publication", {})
    evidence = entry.get("evidence", {})

    return Location(
        country,
        continent,
        raw or country,
        "publication_evidence",
        "resolved",
        str(evidence.get("type", "publication_sample_level")),
        str(publication.get("doi", "")),
        str(publication.get("pmid", "")),
        str(evidence.get("text", "")),
        str(entry.get("confidence", "")),
    )


def resolve_sample_location(
    record: dict[str, Any],
    publication_evidence: list[dict[str, Any]] | None = None,
) -> Location:
    """Resolve geography only from explicit sample-origin/collection fields.

    Compound country values remain ambiguous. They must not be split or
    replaced by a lower-priority field that could describe a laboratory.
    """
    publication_location = _resolve_from_publication_evidence(
        record, publication_evidence or []
    )
    if publication_location is not None:
        return publication_location

    for field in (
        "geo_loc_name",
        "collection_country",
        "country",
        "geographic_location",
        "geographic_location_name",
        "collection_location",
        "isolation_location",
    ):
        raw_value = record.get(field)
        if raw_value is None:
            continue
        raw = str(raw_value).strip()
        if not raw or raw.lower() in {
            "nan", "none", "unknown", "not provided",
            "not collected", "not applicable", "missing", "n/a", "na",
        }:
            continue

        if _is_compound_country_value(raw):
            return Location(None, None, raw, field, "ambiguous")

        country, continent = _convert_country(raw)
        if country:
            return Location(country, continent, raw, field, "resolved")

    return Location(None, None, None, None, "unresolved")


def filter_by_geography(
    records: list[dict[str, Any]],
    continent: str | None = None,
    countries: list[str] | None = None,
    publication_evidence_file: str | Path | None = None,
) -> list[dict[str, Any]]:
    """Annotate runs with resolved sample geography and apply explicit filters."""
    return list(
        iter_records_by_geography(
            records,
            continent=continent,
            countries=countries,
            publication_evidence_file=publication_evidence_file,
        )
    )


def iter_records_by_geography(
    records: list[dict[str, Any]],
    continent: str | None = None,
    countries: list[str] | None = None,
    publication_evidence_file: str | Path | None = None,
) -> Iterator[dict[str, Any]]:
    """Yield geographically annotated records without retaining an extra list."""
    selected_continent = None
    if continent:
        selected_continent = next(
            (name for name in CONTINENTS if name.casefold() == continent.strip().casefold()),
            None,
        )
        if not selected_continent:
            raise ValueError(
                f"Unrecognized continent selection: {continent}. "
                f"Choose from {', '.join(CONTINENTS)}."
            )
    selected_countries: set[str] = set()
    for selected in countries or []:
        selected_countries.add(normalize_country_name(selected))

    publication_evidence = load_publication_evidence(publication_evidence_file)

    for original in records:
        record = dict(original)
        provider_country = record.get("provider_country", record.get("country", ""))
        location = resolve_sample_location(record, publication_evidence)
        record.update(
            {
                "provider_country": provider_country,
                "country": location.country or "Unknown_Country",
                "sample_origin_country": location.country or "",
                "continent": location.continent or "",
                "collection_location_raw": location.raw or "",
                "collection_location_source": location.source_field or "",
                "geography_resolution_status": location.status,
                "geography_resolution_source": location.resolution_source,
                "geography_publication_doi": location.publication_doi,
                "geography_publication_pmid": location.publication_pmid,
                "geography_evidence_text": location.evidence_text,
                "geography_confidence": location.confidence,
            }
        )
        if selected_continent and location.continent != selected_continent:
            continue
        if selected_countries and location.country not in selected_countries:
            continue
        yield record


# INSDC / ENA spell some countries differently from country_converter short names.
_ENA_COUNTRY_ALIASES = {
    "Côte d'Ivoire": ["Cote d'Ivoire", "Ivory Coast"],
    "Congo Republic": ["Republic of the Congo", "Congo"],
    "Congo Dem. Rep.": ["Democratic Republic of the Congo", "Congo"],
    "Congo, Dem. Rep.": ["Democratic Republic of the Congo", "Congo"],
    "DR Congo": ["Democratic Republic of the Congo", "Congo"],
    "Congo": ["Republic of the Congo", "Democratic Republic of the Congo", "Congo"],
    "Eswatini": ["Eswatini", "Swaziland"],
    "Cabo Verde": ["Cabo Verde", "Cape Verde"],
    "Cape Verde": ["Cabo Verde", "Cape Verde"],
    "Tanzania": ["Tanzania", "United Republic of Tanzania"],
    "Gambia": ["Gambia", "The Gambia"],
    "Sao Tome and Principe": ["Sao Tome and Principe", "São Tomé and Príncipe"],
    "Libya": ["Libya", "Libyan Arab Jamahiriya"],
    "Guinea-Bissau": ["Guinea-Bissau", "Guinea Bissau"],
    "Western Sahara": ["Western Sahara"],
}


#: INSDC spellings that differ from the normalized name (INSDC's controlled country list; ENA's `country` is free text
#: copied from it). Applies to any country, not only to one continent.
_INSDC_SPELLINGS = {
    "Vietnam": ["Viet Nam"], "Russia": ["Russian Federation"], "United States": ["USA"], "Türkiye": ["Turkey"],
    "Turkey": ["Turkiye", "Türkiye"], "Czechia": ["Czech Republic"], "Laos": ["Lao People's Democratic Republic", "Laos"],
    "South Korea": ["South Korea", "Republic of Korea"], "North Korea": ["North Korea", "Democratic People's Republic of Korea"],
    "Iran": ["Iran", "Iran, Islamic Republic of"], "Syria": ["Syria", "Syrian Arab Republic"], "Moldova": ["Moldova", "Republic of Moldova"],
    "Palestine": ["Palestine", "Palestinian Territory", "West Bank", "Gaza Strip"], "Bolivia": ["Bolivia", "Plurinational State of Bolivia"],
    "Venezuela": ["Venezuela", "Bolivarian Republic of Venezuela"], "Brunei": ["Brunei", "Brunei Darussalam"],
    "Myanmar": ["Myanmar", "Burma"], "Micronesia": ["Micronesia", "Federated States of Micronesia"],
    "North Macedonia": ["North Macedonia", "Macedonia"], "East Timor": ["East Timor", "Timor-Leste"], "Timor-Leste": ["Timor-Leste", "East Timor"],
}


def ena_country_terms(countries) -> list[str]:
    """Wildcard-ready ENA `country` terms (superset; local filter is exact)."""
    terms: list[str] = []
    for country in countries:
        name = str(country).strip()
        if not name:
            continue
        for term in [name, *_ENA_COUNTRY_ALIASES.get(name, []), *_INSDC_SPELLINGS.get(name, [])]:
            term = term.replace('"', "")
            if term not in terms:
                terms.append(term)
    return terms


@lru_cache(maxsize=64)
def countries_for_region(region: str) -> list[str]:
    """Countries in a UN sub-region (e.g. "Eastern Africa", "South-eastern Asia")."""
    import pycountry

    converter, _ = _country_converter()
    wanted = region.strip().casefold()
    found: set[str] = set()
    for entry in pycountry.countries:
        name, _cont = _convert_country(getattr(entry, "common_name", entry.name))
        if not name:
            continue
        un = converter.convert(names=name, to="UNregion", not_found=None)
        if isinstance(un, str) and un.casefold() == wanted:
            found.add(name)
    if not found:
        raise ValueError(f"Unrecognized geographic region: {region}")
    return sorted(found, key=str.casefold)


def resolve_geography_selection(geography: dict[str, Any] | None) -> list[str] | None:
    """Return the normalized country list selected by a geography block, or None for global.

    Accepts the universal form
        {scope: global|continent|region|countries, continents: [...], regions: [...], countries: [...]}
    and the legacy form {continent: X, countries: [...]}. Any combination is a union.
    """
    geo = geography or {}
    scope = str(geo.get("scope") or "").strip().lower()
    if scope == "global":
        return None
    selected: set[str] = set()
    continents = list(geo.get("continents") or [])
    if geo.get("continent"):
        continents.append(geo["continent"])
    for continent in continents:
        selected.update(countries_for_continent(str(continent)))
    for region in geo.get("regions") or []:
        selected.update(countries_for_region(str(region)))
    for country in geo.get("countries") or []:
        if str(country).strip():
            selected.add(normalize_country_name(str(country)))
    return sorted(selected, key=str.casefold) if selected else None

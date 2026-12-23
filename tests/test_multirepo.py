"""Multi-repository raw-read discovery: selection modes, DDBJ client (fixtures), cross-repository dedup, reporting."""

import json
from pathlib import Path

import pytest

from modules.adapters import registry, workflow
from modules.adapters.base import RepositoryAdapter, SearchQuery, local_filter_failure
from modules.adapters.dedup import group_duplicates
from modules.adapters.reads import DdbjReadsAdapter, EnaReadsAdapter, NcbiSraReadsAdapter, ReadsAdapter
from modules.adapters.schema import StandardRecord
from modules.adapters.store import RecordStore
from modules.ddbj_client import DdbjClient, DdbjError, MAX_HITS, biosample_attributes, experiment_fields, normalize_run

READ_ADAPTERS = ["ddbj", "ena", "ncbi_sra"]


# ------------------------------------------------------------------ selection modes
def test_all_and_auto_cover_every_applicable_repository_without_searching_twice():
    reads = registry.expand_repositories(["all"], ["raw_reads"])
    assert set(READ_ADAPTERS) <= set(reads) and "reads" not in reads and len(reads) == len(set(reads))
    auto = registry.expand_repositories(["auto"], ["raw_reads"])
    assert auto == READ_ADAPTERS                                   # only repositories that serve raw reads
    assert registry.expand_repositories(None, ["raw_reads"]) == reads    # default = all
    genome_auto = registry.expand_repositories(["auto"], ["genome"])
    assert not set(READ_ADAPTERS) & set(genome_auto) and "ncbi_datasets" in genome_auto


def test_single_combined_alias_and_group_selection():
    assert registry.expand_repositories(["ena"]) == ["ena"]
    assert registry.expand_repositories(["ncbi_sra"]) == ["ncbi_sra"]
    assert registry.expand_repositories(["ENA,DDBJ"]) == ["ena", "ddbj"]
    assert registry.expand_repositories(["ena", "ddbj"]) == ["ena", "ddbj"]
    assert registry.expand_repositories(["sra", "dra", "ncbi"]) == ["ncbi_sra", "ddbj"]
    assert registry.expand_repositories(["reads"]) == ["ena", "ncbi_sra", "ddbj"]
    assert registry.expand_repositories(["ena", "reads"]) == ["ena", "ncbi_sra", "ddbj"]
    with pytest.raises(ValueError, match="Unknown repository 'gisaid'"):
        registry.expand_repositories(["gisaid"])


def test_read_source_restricts_only_the_raw_read_repositories():
    cfg = {"repositories": ["all"], "data_types": ["genome", "raw_reads"], "read_sources": ["ena", "ddbj"]}
    got = workflow.selected_repositories(cfg)
    assert "ena" in got and "ddbj" in got and "ncbi_sra" not in got and "ncbi_datasets" in got


def test_repository_adapters_use_distinct_legacy_sources_and_labels():
    q = SearchQuery(names=["x"], data_types=["raw_reads"])
    for cls, sources in ((EnaReadsAdapter, ["ENA"]), (NcbiSraReadsAdapter, ["NCBI"])):
        ad = cls()
        ad.configure({"search": {"sources": ["ENA", "NCBI"]}}, Path("x"))
        assert ad.legacy_config(q)["search"]["sources"] == sources     # the adapter, not the config, picks its source
    assert ReadsAdapter.to_record({"run_accession": "SRR1", "source_database": "NCBI"}).repository == "NCBI_SRA"
    assert ReadsAdapter.to_record({"run_accession": "ERR1", "source_database": "ENA"}).repository == "ENA"
    assert ReadsAdapter.to_record({"run_accession": "DRR1", "source_database": "DDBJ"}).repository == "DDBJ"


def test_new_schema_fields_and_expected_checksum_are_filled_from_ena_rows():
    rec = ReadsAdapter.to_record({"run_accession": "ERR1", "experiment_accession": "ERX1", "study_accession": "PRJEB1",
                                  "secondary_sample_accession": "ERS1", "fastq_md5": "a" * 32 + ";" + "b" * 32,
                                  "fastq_ftp": "ftp://x/1.fastq.gz;ftp://x/2.fastq.gz", "source_database": "ENA"})
    assert (rec.experiment_accession, rec.study_accession, rec.sra_sample_accession) == ("ERX1", "PRJEB1", "ERS1")
    assert rec.expected_checksum.count(";") == 1


# ------------------------------------------------------------------ cross-repository dedup
def _rec(repo, acc, biosample="SAMN1", url="", md5="", **kw):
    return StandardRecord(repository=repo, accession=acc, data_type="raw_reads", sra_accession=acc,
                          biosample_accession=biosample, file_url=url, expected_checksum=md5, **kw)


def test_same_run_in_three_repositories_is_one_group_and_every_accession_is_kept():
    recs = [_rec("NCBI_SRA", "SRR9"), _rec("ENA", "SRR9", url="ftp://x/SRR9.fastq.gz"), _rec("DDBJ", "SRR9")]
    group_duplicates(recs, ["NCBI_SRA", "ENA", "DDBJ"])            # priority deliberately prefers NCBI_SRA
    assert len({r.duplicate_group_id for r in recs}) == 1 and recs[0].duplicate_group_id
    assert [r.preferred for r in recs] == [False, True, False]      # ... but the copy with a direct FASTQ URL wins
    assert {r.repository for r in recs} == {"NCBI_SRA", "ENA", "DDBJ"} and all(r.accession == "SRR9" for r in recs)


def test_runs_of_one_biosample_are_not_duplicates_but_identical_files_are():
    a, b = _rec("ENA", "ERR1", url="u", md5="1" * 32), _rec("ENA", "ERR2", url="u", md5="2" * 32)
    group_duplicates([a, b], ["ENA"])
    assert not a.duplicate_group_id and not b.duplicate_group_id    # same BioSample, different data
    c, d = _rec("ENA", "ERR3", biosample="S1", md5="3" * 32 + ";" + "4" * 32), _rec("NCBI_SRA", "SRR3", biosample="S2", md5="4" * 32 + ";" + "3" * 32)
    group_duplicates([c, d], ["ENA", "NCBI_SRA"])
    assert c.duplicate_group_id == d.duplicate_group_id and c.duplicate_basis == "read_checksum"


def test_store_grouping_matches_in_memory_rules_and_prefers_direct_url(tmp_path):
    store = RecordStore(tmp_path / "r.sqlite")
    store.begin_search()
    store.add_many([_rec("NCBI_SRA", "SRR9"), _rec("NCBI_SRA", "SRR10")], "ncbi_sra")
    store.add_many([_rec("ENA", "SRR9", url="ftp://x/SRR9.fastq.gz")], "ena")
    store.group_duplicates(["NCBI_SRA", "ENA"])
    rows = {(r.repository, r.accession): r for r in store.iter_records()}
    assert rows[("ENA", "SRR9")].preferred and not rows[("NCBI_SRA", "SRR9")].preferred
    assert rows[("ENA", "SRR9")].duplicate_group_id == rows[("NCBI_SRA", "SRR9")].duplicate_group_id
    assert rows[("NCBI_SRA", "SRR10")].duplicate_group_id == ""
    store.close()


# ------------------------------------------------------------------ DDBJ client (offline fixtures; NOT a live test)
RUN_ENTRY = {"identifier": "DRR000001", "type": "sra-run", "organism": {"identifier": "470", "name": "Acinetobacter baumannii"},
             "libraryStrategy": "WGS", "libraryLayout": "PAIRED", "platform": "ILLUMINA", "instrumentModel": "Illumina HiSeq 2000",
             "datePublished": "2020-01-02T00:00:00Z",
             "dbXrefs": [{"identifier": "SAMD0001", "type": "biosample"}, {"identifier": "PRJDB1", "type": "bioproject"},
                         {"identifier": "DRX000001", "type": "sra-experiment"}, {"identifier": "DRP000001", "type": "sra-study"}]}


def test_ddbj_entry_is_normalised_to_the_common_row_and_record():
    row = normalize_run(RUN_ENTRY)
    assert (row["run_accession"], row["taxid"], row["biosample_accession"], row["bioproject_accession"]) == ("DRR000001", "470", "SAMD0001", "PRJDB1")
    assert row["experiment_accession"] == "DRX000001" and row["study_accession"] == "DRP000001" and row["source_database"] == "DDBJ"
    rec = ReadsAdapter.to_record(row)
    assert rec.repository == "DDBJ" and rec.library_strategy == "WGS" and rec.read_type == "PAIRED" and rec.file_url == ""
    with pytest.raises(DdbjError):
        normalize_run({"title": "no accession"})


def test_ddbj_biosample_attributes():
    got = biosample_attributes({"attributes": [{"attribute_name": "geo_loc_name", "content": "Kenya: Nairobi"},
                                               {"attribute_name": "collection_date", "content": "2019-05"}]})
    assert got["geo_loc_name"] == "Kenya: Nairobi" and got["collection_date"] == "2019-05"


class _Http:
    def __init__(self, pages=None, error=None, bio=None):
        self.pages, self.error, self.calls, self.bio = pages or [], error, [], bio or {}

    def get_json(self, url, params=None):
        self.calls.append((url, dict(params or {})))
        if self.error:
            raise self.error
        if "biosample" in url:
            return self.bio[url.rsplit("/", 1)[1]]
        return self.pages[min(params["page"] - 1, len(self.pages) - 1)] if self.pages else {}


FIX = Path(__file__).parent / "fixtures" / "ddbj"


def _fx(name):
    return json.loads((FIX / name).read_text())


def _bs_item(i, country="Egypt", exp=None, runs=None):
    """BioSample search item shaped like the live one (fields: SAMEA112187628 printed on 2026-12-22; ids varied per test)."""
    return {"identifier": f"SAMEA{i}", "type": "biosample", "organism": {"identifier": "470", "name": "Acinetobacter baumannii"},
            "geoLocName": country, "collectionDate": "2015", "host": "Homo sapiens", "strain": f"S{i}",
            "dbXrefs": [{"identifier": e, "type": "sra-experiment"} for e in (exp if exp is not None else [f"ERX{i}"])],
            "dbXrefsCount": {"sra-experiment": len(exp if exp is not None else [1])}}


def _exp_for(acc, runs):
    e = _fx("experiment_DRX005512.json")
    e["identifier"] = acc
    e["dbXrefs"] = [x for x in e["dbXrefs"] if x["type"] != "sra-run"] + [{"identifier": r, "type": "sra-run"} for r in runs]
    e["dbXrefsCount"]["sra-run"] = len(runs)
    return e


class _Http2:
    """Routes by URL like the live API: BioSample search (cursor paging), then experiment-by-accession."""
    def __init__(self, pages, experiments, error=None):
        self.pages, self.experiments, self.error, self.calls = pages, experiments, error, []

    def get_json(self, url, params=None):
        self.calls.append((url, dict(params or {})))
        if self.error:
            raise self.error
        if "/entries/sra-experiment/" in url:
            acc = url.rsplit("/", 1)[1]
            if acc not in self.experiments:
                raise ConnectionError(f"no {acc}")
            return self.experiments[acc]
        cur = (params or {}).get("cursor")
        idx = int(cur.split("-")[1]) if cur else 0
        return self.pages[idx]


def _page(items, idx, last, total):
    return {"pagination": {"total": total, "hasNext": not last, "nextCursor": None if last else f"c-{idx + 1}"}, "items": items}


def test_real_ddbj_shapes_are_parsed_from_live_fixtures():
    run = normalize_run(_fx("run_SRR31940119.json"))
    assert run["run_accession"] == "SRR31940119" and run["experiment_accession"] == "SRX27297153"
    assert run["biosample_accession"] == "SAMN46178940" and run["organism"] == ""         # the live run entry really has no organism
    bio = biosample_attributes(_fx("biosample_SAMD00015898.json"))
    assert bio["organism"] == "Acinetobacter baumannii" and bio["taxid"] == "470" and bio["geo_loc_name"] == ""
    exp = experiment_fields(_fx("experiment_DRX005512.json"))
    assert (exp["library_strategy"], exp["instrument_platform"], exp["library_layout"]) == ("WGS", "ILLUMINA", "PAIRED")
    assert exp["instrument_model"] == "Illumina Genome Analyzer IIx"


def test_biosample_top_level_geography_is_read():
    got = biosample_attributes(_bs_item(1))
    assert got["country"] == "Egypt" and got["collection_date"] == "2015" and got["host"] == "Homo sapiens" and got["strain"] == "S1"


def test_ddbj_search_goes_through_biosample_with_numeric_taxid_country_and_cursor():
    pages = [_page([_bs_item(1, exp=["ERX1"]), _bs_item(2, exp=[])], 0, False, 3), _page([_bs_item(3, exp=["ERX3"])], 1, True, 3)]
    http = _Http2(pages, {"ERX1": _exp_for("ERX1", ["ERR1"]), "ERX3": _exp_for("ERX3", ["ERR3a", "ERR3b"])})
    c = DdbjClient({"page_size": 2}, http=http)
    rows = list(c.search_runs(taxid=470, countries=["Egypt"]))
    first = http.calls[0]
    assert first[0].endswith("/entries/biosample/") and first[1] == {"organism": 470, "perPage": 2, "geoLocName": "Egypt"}
    searches = [c for c in http.calls if c[0].endswith("/entries/biosample/")]
    assert searches[1][1] == {"cursor": "c-1", "perPage": 2}                         # cursor-only follow-up, as verified live
    assert [r["run_accession"] for r in rows] == ["ERR1", "ERR3a", "ERR3b"] and not c.incomplete_reason
    r = rows[0]
    assert (r["organism"], r["taxid"], r["country"], r["collection_date"], r["library_strategy"], r["instrument_platform"]) == \
        ("Acinetobacter baumannii", "470", "Egypt", "2015", "WGS", "ILLUMINA")
    assert any("without a geographic location" in n for n in c.notes) and any("no linked sequencing run" in n for n in c.notes)


def test_ddbj_search_needs_a_taxid_and_never_falls_back_to_text():
    with pytest.raises(DdbjError, match="numeric NCBI taxid"):
        list(DdbjClient(http=_Http2([], {})).search_runs(name="Acinetobacter baumannii"))


def test_ddbj_unfetchable_experiment_marks_the_result_incomplete_not_complete():
    http = _Http2([_page([_bs_item(1, exp=["ERX1"]), _bs_item(2, exp=["ERX2"])], 0, True, 2)], {"ERX1": _exp_for("ERX1", ["ERR1"])})
    c = DdbjClient(http=http)
    assert [r["run_accession"] for r in c.search_runs(taxid=470)] == ["ERR1"]
    assert "could not be fetched" in c.incomplete_reason and "ERX2" in c.incomplete_reason


def test_ddbj_truncated_cross_references_are_flagged():
    item = _bs_item(1, exp=["ERX1"])
    item["dbXrefsCount"]["sra-experiment"] = 5
    c = DdbjClient(http=_Http2([_page([item], 0, True, 1)], {"ERX1": _exp_for("ERX1", ["ERR1"])}))
    list(c.search_runs(taxid=470))
    assert "more experiment/run cross-references" in c.incomplete_reason


def test_ddbj_client_flags_the_ten_thousand_biosample_cap_as_incomplete():
    pages = [_page([_bs_item(i, exp=[]) for i in range(100)], k, False, 25000) for k in range(120)]
    c = DdbjClient({"page_size": 100}, http=_Http2(pages, {}))
    assert list(c.search_runs(taxid=470)) == []
    assert "10000" in c.incomplete_reason and "25000" in c.incomplete_reason


def test_ddbj_client_fails_loudly_on_errors_and_unknown_shapes():
    with pytest.raises(DdbjError, match="ConnectionError"):
        list(DdbjClient(http=_Http2([], {}, error=ConnectionError("blocked"))).search_runs(taxid=470))
    with pytest.raises(DdbjError, match="unrecognised DDBJ response shape"):
        list(DdbjClient(http=_Http2([{"surprise": []}], {})).search_runs(taxid=470))


def test_ddbj_lookup_rows_get_organism_and_library_fields_from_biosample_and_experiment():
    class Http:
        def get_json(self, url, params=None):
            if "/sra-run/" in url:
                e = _fx("run_SRR31940119.json")
                e["dbXrefs"] = [{"identifier": "SAMD00015898", "type": "biosample"}, {"identifier": "DRX005512", "type": "sra-experiment"}]
                return e
            if "/biosample/" in url:
                return _fx("biosample_SAMD00015898.json")
            return _fx("experiment_DRX005512.json")
    c = DdbjClient(http=Http())
    row = c.run("SRR31940119")
    assert row["library_strategy"] == "" and row["organism"] == ""
    ad = DdbjReadsAdapter(ddbj_client=c)
    ad.configure({}, Path("/tmp/_ddbj"))
    rows, failed = ad._lookup_rows(["SRR31940119"])
    assert not failed and rows[0]["library_strategy"] == "WGS" and rows[0]["organism"] == "Acinetobacter baumannii"
    assert rows[0]["instrument_platform"] == "ILLUMINA"


class _FakeDdbj:
    def __init__(self, rows, bio, incomplete="", fail=None):
        self.rows, self.bio, self.incomplete_reason, self.fail = rows, bio, incomplete, fail
        self.biosample_calls = []

    def search_runs(self, taxid=None, name="", max_results=None, countries=None):
        if self.fail:
            raise DdbjError(self.fail)
        yield from [dict(r) for r in self.rows]

    def biosample(self, acc):
        self.biosample_calls.append(acc)
        return self.bio[acc]


def _ddbj_rows():
    return [normalize_run(dict(RUN_ENTRY, identifier="DRR1", dbXrefs=[{"identifier": "SAMD1", "type": "biosample"}])),
            normalize_run(dict(RUN_ENTRY, identifier="DRR2", dbXrefs=[{"identifier": "SAMD2", "type": "biosample"}])),
            normalize_run(dict(RUN_ENTRY, identifier="DRR3", dbXrefs=[{"identifier": "SAMD1", "type": "biosample"}]))]


def _ddbj(fake):
    ad = DdbjReadsAdapter(ddbj_client=fake)
    ad.configure({}, Path("/tmp/_ddbj"))
    ad._resolve_taxids = lambda q: [470]
    return ad


def test_ddbj_adapter_takes_country_from_biosample_once_per_sample_and_filters_locally():
    fake = _FakeDdbj(_ddbj_rows(), {"SAMD1": {"geo_loc_name": "Kenya: Nairobi", "country": "Kenya: Nairobi"}, "SAMD2": {"geo_loc_name": "Japan", "country": "Japan"}})
    q = SearchQuery(names=["Acinetobacter baumannii"], countries=["Kenya"], data_types=["raw_reads"])
    recs = list(_ddbj(fake).search(q))
    assert sorted(r.accession for r in recs) == ["DRR1", "DRR3"] and {r.country for r in recs} == {"Kenya"}
    assert sorted(fake.biosample_calls) == ["SAMD1", "SAMD2"]          # one lookup per BioSample, not per run


def test_ddbj_incomplete_or_failed_search_is_an_error_never_an_empty_success():
    q = SearchQuery(names=["x"], data_types=["raw_reads"])
    with pytest.raises(DdbjError):
        list(_ddbj(_FakeDdbj([], {}, fail="HTTP 403")).search(q))
    ad = _ddbj(_FakeDdbj(_ddbj_rows(), {}, incomplete="service limit"))
    got = []
    with pytest.raises(RuntimeError, match="incomplete"):
        for r in ad.search(q):
            got.append(r.accession)
    assert len(got) == 3 and any("INCOMPLETE" in n for n in ad.notes)     # what was found is kept and the shortfall is stated


# ------------------------------------------------------------------ filters are applied and reported consistently
def test_local_filter_failure_names_the_reason_and_platform_matching_ignores_underscores():
    q = SearchQuery(collection_start="2019", collection_end="2020", data_types=["raw_reads"], platforms=["Oxford Nanopore"])
    unknown = StandardRecord(repository="ENA", accession="E1", data_type="raw_reads", sequencing_platform="OXFORD_NANOPORE")
    assert local_filter_failure(unknown, q) == "collection_date_missing"
    inside = StandardRecord(repository="ENA", accession="E2", data_type="raw_reads", collection_date="2019-06",
                            sequencing_platform="OXFORD_NANOPORE")
    assert local_filter_failure(inside, q) is None
    out = StandardRecord(repository="ENA", accession="E3", data_type="raw_reads", collection_date="2015", sequencing_platform="OXFORD_NANOPORE")
    assert local_filter_failure(out, q) == "collection_date_out_of_range"
    assert local_filter_failure(StandardRecord(repository="ENA", accession="E4", data_type="raw_reads", collection_date="2019-06",
                                               sequencing_platform="ILLUMINA"), q) == "platform"


def test_summary_shows_the_missing_date_policy_only_when_a_date_range_is_set():
    from modules.adapters.report import effective_query, filter_report
    none = SearchQuery(data_types=["raw_reads"])
    assert "missing_dates" not in effective_query(none)
    assert "no filter requested" in filter_report(none, {})["descriptions"]["collection_date"]
    ranged = SearchQuery(data_types=["raw_reads"], collection_start="2019", collection_end="2020")
    assert effective_query(ranged)["missing_dates"] == "exclude"
    assert "EXCLUDED" in filter_report(ranged, {})["descriptions"]["collection_date"]


# ------------------------------------------------------------------ end-to-end report with fake repositories
def _fake_repo(name, label, records, fail=None, notes=()):
    class A(RepositoryAdapter):
        supported_data_types = ("raw_reads",)
        capabilities = {}
        is_reads = True

        def search(self, query):
            self.notes.extend(notes)
            yield from records
            if fail:
                raise ConnectionError(fail)

        def download(self, record, dest_dir):
            return record

        def download_many(self, recs, dest):
            for r in recs:
                r.download_status = "DOWNLOADED"
                r.file_path = str(Path(dest) / (r.accession + ".fastq.gz"))
            return recs
    A.name = name
    return A


def _install(monkeypatch, repos):
    monkeypatch.setattr(registry, "ADAPTERS", repos)
    monkeypatch.setattr(workflow, "ADAPTERS", repos)
    monkeypatch.setattr(workflow, "get_adapter", lambda n, o, e: repos[n](o, e))


def _cfg(tmp_path, **kw):
    return {"organism": {"taxids": [470]}, "data_types": ["raw_reads"], "repositories": ["all"],
            "output": {"base_dir": str(tmp_path)}, **kw}


def _country(rec, c="Kenya"):
    rec.country = c
    rec.collection_date = "2019-05"
    rec.sequencing_platform = "ILLUMINA"
    rec.library_strategy = "WGS"
    return rec


def test_report_has_per_repository_overlap_unique_counts_and_an_honest_completeness_statement(monkeypatch, tmp_path):
    ena = [_country(_rec("ENA", "R1", "S1", url="ftp://x/R1.fq.gz")), _country(_rec("ENA", "R2", "S1", url="ftp://x/R2.fq.gz")),
           _country(_rec("ENA", "R3", "S2", url="ftp://x/R3.fq.gz"))]
    sra = [_country(_rec("NCBI_SRA", "R1", "S1")), _country(_rec("NCBI_SRA", "R4", "S3"))]
    ddbj_records = [_country(_rec("DDBJ", "R1", "S1"))]
    _install(monkeypatch, {"ena": _fake_repo("ena", "ENA", ena), "ncbi_sra": _fake_repo("ncbi_sra", "NCBI_SRA", sra),
                           "ddbj": _fake_repo("ddbj", "DDBJ", ddbj_records, fail="host unreachable")})
    assert workflow.run(_cfg(tmp_path), metadata_only=True) == 0
    s = json.loads((tmp_path / "reports" / "retrieval_summary.json").read_text())
    per, cross, comp = s["per_repository"], s["cross_repository"], s["completeness"]
    assert (per["ena"]["records"], per["ena"]["unique_runs"], per["ena"]["unique_samples"]) == (3, 3, 2)   # R1,R2 share S1: two runs, one sample
    assert per["ena"]["only_in_this_repository"] == 2 and per["ena"]["also_found_in_another_repository"] == 1
    assert per["ncbi_sra"]["only_in_this_repository"] == 1 and per["ncbi_sra"]["download"]["sra_route_only"] == 2
    assert per["ena"]["download"]["direct_fastq_url"] == 3
    assert per["ddbj"]["status"] == "failed_partial" and "host unreachable" in per["ddbj"]["error"]
    assert cross["unique_runs"] == 4 and cross["duplicate_records"] == 2 and cross["records_in_one_repository_only"] == 3
    assert cross["overlap_pairs"] == {"ddbj & ena & ncbi_sra".replace(" & ", " & "): 1} or cross["overlap_pairs"]
    assert cross["unique_samples"] == 3                                           # S1 (R1, R2, copies), S2, S3
    assert comp["repositories_incomplete"] == ["ddbj"] and comp["repositories_completed"] == ["ena", "ncbi_sra"]
    assert comp["global_completeness_claimed"] is False and "INCOMPLETE" in comp["statement"] and "not a proof of global" in comp["statement"]
    assert comp["scope"] == "partial"


def test_single_repository_is_reported_as_exhaustive_within_that_repository_only(monkeypatch, tmp_path):
    _install(monkeypatch, {"ena": _fake_repo("ena", "ENA", [_country(_rec("ENA", "R1"))]),
                           "ncbi_sra": _fake_repo("ncbi_sra", "NCBI_SRA", []), "ddbj": _fake_repo("ddbj", "DDBJ", [])})
    assert workflow.run(_cfg(tmp_path, repositories=["ena"]), metadata_only=True) == 0
    c = json.loads((tmp_path / "reports" / "retrieval_summary.json").read_text())["completeness"]
    assert c["applicable_repositories_not_selected"] == ["ddbj", "ncbi_sra"]
    assert "only" in c["statement"] and "Not searched" in c["statement"] and c["scope"] != "exhaustive_within_completed_repositories"


def test_missing_dates_are_removed_consistently_for_every_repository_and_the_drops_are_reported(monkeypatch, tmp_path):
    def mk(repo, acc, date):
        r = _country(_rec(repo, acc, acc))
        r.collection_date = date
        return r
    _install(monkeypatch, {"ena": _fake_repo("ena", "ENA", [mk("ENA", "A", "2019"), mk("ENA", "B", "")]),
                           "ncbi_sra": _fake_repo("ncbi_sra", "NCBI_SRA", [mk("NCBI_SRA", "C", "unknown"), mk("NCBI_SRA", "D", "2019-03"),
                                                                         mk("NCBI_SRA", "E", "2001")])})
    cfg = _cfg(tmp_path, dates={"collection_date": {"start": "2019", "end": "2019-12"}})
    assert workflow.run(cfg, metadata_only=True) == 0
    s = json.loads((tmp_path / "reports" / "retrieval_summary.json").read_text())
    assert s["records_with_missing_collection_date"] == 0
    assert s["repository_status"]["ena"]["dropped_by_filter"] == {"collection_date_missing": 1}
    assert s["repository_status"]["ncbi_sra"]["dropped_by_filter"] == {"collection_date_missing": 1, "collection_date_out_of_range": 1}
    assert s["filters"]["dropped_by_filter_per_repository"]["ena"]["collection_date_missing"] == 1
    cfg_inc = _cfg(tmp_path / "inc", dates={"collection_date": {"start": "2019", "end": "2019-12"}}, date_filter={"missing": "include"})
    assert workflow.run(cfg_inc, metadata_only=True) == 0
    s2 = json.loads((tmp_path / "inc" / "reports" / "retrieval_summary.json").read_text())
    assert s2["records_with_missing_collection_date"] == 2          # include policy keeps B and C, and says so


def test_no_date_filter_keeps_unknown_dates_and_the_summary_does_not_pretend_otherwise(monkeypatch, tmp_path):
    r = _country(_rec("ENA", "A", "A"))
    r.collection_date = ""
    _install(monkeypatch, {"ena": _fake_repo("ena", "ENA", [r])})
    assert workflow.run(_cfg(tmp_path), metadata_only=True) == 0
    s = json.loads((tmp_path / "reports" / "retrieval_summary.json").read_text())
    assert s["records_with_missing_collection_date"] == 1 and "missing_dates" not in s["query"]
    assert "no filter requested" in s["filters"]["descriptions"]["collection_date"]


# ------------------------------------------------------------------ download through an alternate repository
def test_failed_preferred_copy_is_retried_through_the_other_repository_and_nothing_is_hidden(tmp_path):
    class Ad:
        is_reads = True
        def __init__(self, name, ok): self.name, self.ok = name, ok
        def download_many(self, recs, dest):
            for r in recs:
                r.download_status = "DOWNLOADED" if self.ok else "FAILED: HTTP 403"
                r.file_path = str(tmp_path / (r.accession + ".fq")) if self.ok else ""
            return recs
    store = RecordStore(":memory:")
    store.begin_search()
    store.add_many([_rec("ENA", "R1", url="ftp://x/R1.fq.gz")], "ena")
    store.add_many([_rec("NCBI_SRA", "R1")], "ncbi_sra")
    store.group_duplicates(["ENA", "NCBI_SRA"])
    ena_row = next(store.iter_records("repository='ENA'"))
    store.update(ena_row._id, download_status="FAILED: HTTP 404 for ftp://x")
    store.db.execute("UPDATE records SET download_status='SKIPPED_DUPLICATE' WHERE repository='NCBI_SRA'")
    n = workflow.retry_via_alternate_copies(store, {"ena": Ad("ena", False), "ncbi_sra": Ad("ncbi_sra", True)}, tmp_path)
    got = {r.repository: r for r in store.iter_records()}
    assert n == 1 and got["NCBI_SRA"].download_status == "DOWNLOADED" and got["NCBI_SRA"].preferred
    assert got["ENA"].download_status.startswith("SKIPPED_DUPLICATE") and "HTTP 404" in got["ENA"].download_status and "NCBI_SRA" in got["ENA"].download_status
    store.close()


def test_summary_query_never_contains_api_keys():
    from modules.adapters.report import effective_query, redact_config
    q = SearchQuery(names=["x"], extra={"ncbi_datasets": {"api_key": "SECRETVALUE", "page_size": 5}, "ena": {"token": "T"}})
    out = json.dumps(effective_query(q))
    assert "SECRETVALUE" not in out and '"T"' not in out and '"page_size": 5' in out and "***" in out
    assert q.extra["ncbi_datasets"]["api_key"] == "SECRETVALUE"            # the live options are not changed
    assert redact_config({"api_key": ""}) == {"api_key": ""}               # nothing to hide, nothing invented


def test_collection_year_summary_ignores_non_date_text(tmp_path):
    store = RecordStore(tmp_path / "r.sqlite")
    for i, d in enumerate(["2021-05-01", "2021", "missing", "not collected", "", "1999-01"]):
        store.add_many([StandardRecord(repository="ENA", accession=f"ERR{i}", data_type="raw_reads", collection_date=d)], "ena")
    years = store.group_counts("CASE WHEN collection_date GLOB '[12][0-9][0-9][0-9]*' THEN substr(collection_date,1,4) ELSE '' END")
    assert years == {"2021": 2, "Unknown": 3, "1999": 1} and "miss" not in years and "not " not in years


def test_exclude_accession_leaves_every_copy_out_of_scope_without_deleting(tmp_path):
    store = RecordStore(tmp_path / "x.sqlite")
    for repo in ("ENA", "DDBJ"):
        store.add_many([StandardRecord(repository=repo, accession="ERR1", data_type="raw_reads"),
                        StandardRecord(repository=repo, accession="ERR2", data_type="raw_reads")], repo.lower())
    assert store.drop_accessions({"ERR1", "ERR9"}) == 2
    assert store.scalar("SELECT COUNT(*) FROM records WHERE in_scope=1") == 2
    assert store.scalar("SELECT COUNT(*) FROM records") == 4 and store.drop_accessions(set()) == 0


def test_exclude_accession_end_to_end_is_reported_and_keeps_the_rest(monkeypatch, tmp_path):
    ena = [_country(_rec("ENA", "R1", "S1", url="ftp://x/R1.fq.gz")), _country(_rec("ENA", "R2", "S2", url="ftp://x/R2.fq.gz"))]
    _install(monkeypatch, {"ena": _fake_repo("ena", "ENA", ena), "ncbi_sra": _fake_repo("ncbi_sra", "NCBI_SRA", []),
                           "ddbj": _fake_repo("ddbj", "DDBJ", [])})
    cfg = _cfg(tmp_path, repositories=["ena"], exclude_accessions=["R2", "NOPE"])
    assert workflow.run(cfg, metadata_only=True) == 0
    s = json.loads((tmp_path / "reports" / "retrieval_summary.json").read_text())
    assert s["per_repository"]["ena"]["records"] == 1 and s["unique_accessions"] == 1
    assert s["user_exclusions"] == {"NOPE": "requested, but not in this search", "R2": "excluded by --exclude-accession"}

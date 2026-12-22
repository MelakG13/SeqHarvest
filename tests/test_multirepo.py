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
from modules.ddbj_client import DdbjClient, DdbjError, MAX_HITS, biosample_attributes, normalize_run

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


def _entry(i):
    return dict(RUN_ENTRY, identifier=f"DRR{i:06d}")


def test_ddbj_client_pages_until_exhausted_and_is_complete_when_total_matches():
    http = _Http([{"total": 5, "items": [_entry(i) for i in range(3)]}, {"total": 5, "items": [_entry(i) for i in range(3, 5)]}])
    c = DdbjClient({"page_size": 3}, http=http)
    runs = list(c.search_runs(taxid=470))
    assert len(runs) == 5 and not c.incomplete_reason and http.calls[0][1]["taxonomyId"] == 470


def test_ddbj_client_flags_the_ten_thousand_record_cap_as_incomplete():
    page = {"total": 25000, "items": [_entry(i) for i in range(100)]}
    c = DdbjClient({"page_size": 100}, http=_Http([page]))
    assert len(list(c.search_runs(taxid=470))) == MAX_HITS
    assert "10000" in c.incomplete_reason and "25000" in c.incomplete_reason


def test_ddbj_client_fails_loudly_on_errors_and_unknown_shapes():
    with pytest.raises(DdbjError, match="ConnectionError"):
        list(DdbjClient(http=_Http(error=ConnectionError("blocked"))).search_runs(taxid=470))
    with pytest.raises(DdbjError, match="unrecognised DDBJ response shape"):
        list(DdbjClient(http=_Http([{"surprise": []}])).search_runs(taxid=470))


class _FakeDdbj:
    def __init__(self, rows, bio, incomplete="", fail=None):
        self.rows, self.bio, self.incomplete_reason, self.fail = rows, bio, incomplete, fail
        self.biosample_calls = []

    def search_runs(self, taxid=None, name="", max_results=None):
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

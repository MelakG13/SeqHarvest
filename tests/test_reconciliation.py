"""Fixture-based tests for cross-repository reconciliation and optional expanded discovery.

Every repository here is a scripted fake: nothing contacts ENA, NCBI or DDBJ. Whether the real lookups behave the same
way is a separate, live question (docs/VALIDATION.md, section 5c)."""

import json
from pathlib import Path

import pytest

from modules.adapters import registry, workflow
from modules.adapters.base import LookupResult, RepositoryAdapter, SearchQuery
from modules.adapters.expand import classify
from modules.adapters.reads import DdbjReadsAdapter, EnaReadsAdapter
from modules.adapters.schema import StandardRecord
from modules.ddbj_client import DdbjClient, DdbjError, normalize_run

DOWNLOADED = []


def rec(repo, acc, sample="SAMN1", project="PRJNA1", country="Kenya", taxid="470", url="", **kw):
    return StandardRecord(repository=repo, accession=acc, data_type="raw_reads", sra_accession=acc,
                          biosample_accession=sample, bioproject_accession=project, country=country, taxid=taxid,
                          pathogen="Acinetobacter baumannii" if taxid == "470" else ("" if not taxid else "Other species"),
                          collection_date="2019-05", sequencing_platform="ILLUMINA", library_strategy="WGS",
                          file_url=url, **kw)


def fake(name, searched=(), catalog=None, unavailable="", failed=None, expansion=None):
    """A repository whose search returns `searched`, whose accession lookup sees `catalog` and whose
    BioProject/BioSample expansion returns `expansion` ({accession: [records]})."""
    catalog = catalog or {}
    failed = failed or {}
    expansion = expansion or {}
    calls = {"lookup": [], "expand": []}

    class A(RepositoryAdapter):
        supported_data_types = ("raw_reads",)
        capabilities = {}
        is_reads = True

        def search(self, query):
            yield from searched

        def download(self, record, dest_dir):
            return record

        def download_many(self, recs, dest):
            for r in recs:
                r.download_status = "DOWNLOADED"
                r.file_path = str(Path(dest) / (r.accession + ".fastq.gz"))
                DOWNLOADED.append((r.repository, r.accession))
            return recs

        def lookup_accessions(self, accessions, query):
            calls["lookup"].append(list(accessions))
            if unavailable:
                raise ConnectionError(unavailable)
            out = LookupResult()
            for a in accessions:
                if a in failed:
                    out.failed[a] = failed[a]
                elif a in catalog:
                    out.found.append(catalog[a])
                else:
                    out.not_found.add(a)
            # a repository may also return other runs of the same BioSample; the reconciler must ignore them
            out.found.extend(extra for key, extra in catalog.items() if key not in accessions and key.startswith("EXTRA"))
            return out

        def expand_accessions(self, kind, accessions, query, max_runs):
            calls["expand"].append((kind, list(accessions)))
            if unavailable:
                raise ConnectionError(unavailable)
            out = LookupResult()
            for a in accessions:
                out.found.extend(r for r in expansion.get(a, []))
            return out
    A.name = name
    A.calls = calls
    return A


def install(monkeypatch, repos):
    monkeypatch.setattr(registry, "ADAPTERS", repos)
    monkeypatch.setattr(workflow, "ADAPTERS", repos)
    monkeypatch.setattr(workflow, "get_adapter", lambda n, o, e: repos[n](o, e))


def cfg(tmp_path, repositories=("ena",), **kw):
    return {"organism": {"taxids": [470]}, "data_types": ["raw_reads"], "repositories": list(repositories),
            "geography": {"countries": ["Kenya"]}, "output": {"base_dir": str(tmp_path)}, **kw}


def summary(tmp_path):
    return json.loads((tmp_path / "reports" / "retrieval_summary.json").read_text())


def table(tmp_path):
    lines = (tmp_path / "reports" / "reconciliation.tsv").read_text().splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, line.split("\t"))) for line in lines[1:]]


def metadata(tmp_path):
    import csv
    with open(tmp_path / "metadata" / "standardized_metadata.tsv", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------------------------------------------------------- reconciliation
def test_single_repository_run_is_reconciled_against_every_other_applicable_repository(monkeypatch, tmp_path):
    ena = [rec("ENA", "R1", url="ftp://x/R1.fastq.gz"), rec("ENA", "R2", sample="SAMN2", url="ftp://x/R2.fastq.gz")]
    ncbi_copy = rec("NCBI_SRA", "R1", country="", taxid="")          # its own (poorer) metadata
    repos = {"ena": fake("ena", ena), "ncbi_sra": fake("ncbi_sra", catalog={"R1": ncbi_copy}),
             "ddbj": fake("ddbj", unavailable="host blocked (403)")}
    install(monkeypatch, repos)
    assert workflow.run(cfg(tmp_path), metadata_only=True) == 0
    s = summary(tmp_path)["reconciliation"]
    rows = {(r["source_accession"], r["target_repository"]): r["status"] for r in table(tmp_path)}
    assert rows == {("R1", "ncbi_sra"): "found", ("R2", "ncbi_sra"): "not_found",
                    ("R1", "ddbj"): "could_not_check", ("R2", "ddbj"): "could_not_check"}
    assert s["query_discovered_records"] == {"ena": 2}
    assert s["reconciliation_discovered_records"] == {"ncbi_sra": 1}
    assert s["confirmed_in_multiple_repositories"]["runs_found_in_another_repository_by_lookup"] == 1
    assert s["confirmed_in_multiple_repositories"]["groups_completed_by_reconciliation"] == 1
    # R2: not in NCBI_SRA, DDBJ unreachable -> it must NOT be called "not located"
    assert s["not_located_in_other_repositories"]["total"] == 0
    assert s["partly_checked"]["runs"] == 1
    assert list(s["repositories_that_could_not_be_checked"]) == ["ddbj"]
    assert "COULD NOT BE CHECKED" in s["statement"] and "nothing can be said" in s["statement"]
    assert "no matching" not in s["statement"].lower()


def test_original_search_results_stay_separate_and_all_accessions_are_kept(monkeypatch, tmp_path):
    ena = [rec("ENA", "R1", url="ftp://x/R1.fastq.gz", experiment_accession="ERX1")]
    ncbi = rec("NCBI_SRA", "R1", country="", taxid="", experiment_accession="SRX9")
    install(monkeypatch, {"ena": fake("ena", ena), "ncbi_sra": fake("ncbi_sra", catalog={"R1": ncbi})})
    assert workflow.run(cfg(tmp_path), metadata_only=True) == 0
    rows = {r["repository"]: r for r in metadata(tmp_path)}
    assert rows["ENA"]["discovery_method"] == "query" and rows["ENA"]["country"] == "Kenya"
    assert rows["ENA"]["experiment_accession"] == "ERX1"
    assert rows["NCBI_SRA"]["discovery_method"] == "reconciliation"
    assert "R1" in rows["NCBI_SRA"]["discovery_detail"] and "ena" in rows["NCBI_SRA"]["discovery_detail"]
    assert rows["NCBI_SRA"]["country"] == "" and rows["NCBI_SRA"]["experiment_accession"] == "SRX9"   # own metadata, untouched
    assert rows["ENA"]["duplicate_group_id"] == rows["NCBI_SRA"]["duplicate_group_id"] != ""
    # original payloads are both preserved
    originals = [json.loads(x) for x in (tmp_path / "metadata" / "original_metadata.jsonl").read_text().splitlines()]
    assert {o["repository"] for o in originals} == {"ENA", "NCBI_SRA"}


def test_unavailable_repository_is_never_reported_as_having_no_matching_records(monkeypatch, tmp_path):
    ena = [rec("ENA", "R1", url="u"), rec("ENA", "R2", url="u")]
    install(monkeypatch, {"ena": fake("ena", ena), "ncbi_sra": fake("ncbi_sra", unavailable="timeout"),
                          "ddbj": fake("ddbj", failed={"R1": "HTTP 403", "R2": "HTTP 403"})})
    assert workflow.run(cfg(tmp_path), metadata_only=True) == 0
    s = summary(tmp_path)["reconciliation"]
    assert {r["status"] for r in table(tmp_path)} == {"could_not_check"}
    assert s["not_located_in_other_repositories"]["total"] == 0
    assert s["not_checked_at_all"]["runs"] == 2
    assert set(s["repositories_that_could_not_be_checked"]) == {"ncbi_sra", "ddbj"}
    assert s["per_target"]["ncbi_sra"]["error"].startswith("ConnectionError")


def test_run_missing_everywhere_that_answered_is_reported_as_not_located(monkeypatch, tmp_path):
    install(monkeypatch, {"ena": fake("ena", [rec("ENA", "R1", url="u")]), "ncbi_sra": fake("ncbi_sra"), "ddbj": fake("ddbj")})
    assert workflow.run(cfg(tmp_path), metadata_only=True) == 0
    s = summary(tmp_path)["reconciliation"]
    assert s["not_located_in_other_repositories"] == {"total": 1, "by_source_repository": {"ena": 1},
                                                     "meaning": "every other repository that was asked answered, and none has the run"}


def test_runs_of_one_biosample_are_reconciled_individually_and_never_collapsed(monkeypatch, tmp_path):
    ena = [rec("ENA", "R1", url="a"), rec("ENA", "R2", url="b"), rec("ENA", "R3", url="c")]     # same BioSample SAMN1
    ncbi = {"R1": rec("NCBI_SRA", "R1"), "EXTRA9": rec("NCBI_SRA", "R9")}                       # R9: same sample, never asked for
    install(monkeypatch, {"ena": fake("ena", ena), "ncbi_sra": fake("ncbi_sra", catalog=ncbi), "ddbj": fake("ddbj")})
    assert workflow.run(cfg(tmp_path), metadata_only=True) == 0
    got = metadata(tmp_path)
    assert sorted((r["repository"], r["accession"]) for r in got) == [
        ("ENA", "R1"), ("ENA", "R2"), ("ENA", "R3"), ("NCBI_SRA", "R1")]          # R9 was not pulled in
    groups = {r["accession"]: r["duplicate_group_id"] for r in got if r["repository"] == "ENA"}
    assert len(set(groups.values())) == 3 or groups["R2"] == "" and groups["R3"] == ""
    assert groups["R1"] != "" and groups["R1"] not in (groups["R2"], groups["R3"])
    assert {r["status"] for r in table(tmp_path) if r["source_accession"] in ("R2", "R3") and r["target_repository"] == "ncbi_sra"} == {"not_found"}


def test_runs_found_by_two_repositories_in_the_query_are_not_looked_up_again(monkeypatch, tmp_path):
    ncbi_cls = fake("ncbi_sra", [rec("NCBI_SRA", "R1")])
    ena_cls = fake("ena", [rec("ENA", "R1", url="u"), rec("ENA", "R2", url="u")])
    install(monkeypatch, {"ena": ena_cls, "ncbi_sra": ncbi_cls, "ddbj": fake("ddbj")})
    assert workflow.run(cfg(tmp_path, repositories=["ena", "ncbi_sra"]), metadata_only=True) == 0
    assert ncbi_cls.calls["lookup"] == [["R2"]]                 # R1 is already confirmed by the query itself
    assert summary(tmp_path)["reconciliation"]["confirmed_in_multiple_repositories"]["groups_found_by_the_query_in_several_repositories"] == 1


def test_reconciliation_can_be_switched_off_and_is_then_reported_as_not_run(monkeypatch, tmp_path):
    ncbi_cls = fake("ncbi_sra", catalog={"R1": rec("NCBI_SRA", "R1")})
    install(monkeypatch, {"ena": fake("ena", [rec("ENA", "R1", url="u")]), "ncbi_sra": ncbi_cls})
    assert workflow.run(cfg(tmp_path, reconciliation={"enabled": False}), metadata_only=True) == 0
    assert ncbi_cls.calls["lookup"] == []
    assert summary(tmp_path)["reconciliation"]["statement"] == "Reconciliation was not run."


def test_adapter_without_lookup_support_is_could_not_check_not_not_found(monkeypatch, tmp_path):
    class Plain(RepositoryAdapter):                 # inherits the default lookup_accessions (NotImplementedError)
        supported_data_types = ("raw_reads",)
        is_reads = True
        name = "ddbj"
        def search(self, q): return iter(())
        def download(self, r, d): return r
    install(monkeypatch, {"ena": fake("ena", [rec("ENA", "R1", url="u")]), "ddbj": Plain})
    assert workflow.run(cfg(tmp_path), metadata_only=True) == 0
    assert {r["status"] for r in table(tmp_path)} == {"could_not_check"}
    assert "does not support accession lookup" in table(tmp_path)[0]["detail"]


# ---- the real adapters' lookup, against fake clients
class FakeClient:
    def __init__(self, rows=(), failed=None):
        self.rows, self.failed, self.asked = list(rows), failed or {}, []

    def lookup_runs(self, source, accessions, batch_size=40):
        self.asked.append((source, list(accessions)))
        return {"rows": [r for r in self.rows if r["run_accession"] in accessions], "failed": dict(self.failed)}


def test_ena_adapter_lookup_separates_found_not_found_and_failed():
    row = {"run_accession": "ERR1", "sample_accession": "SAMEA1", "scientific_name": "X", "tax_id": "1", "source_database": "ENA",
           "fastq_ftp": "ftp.sra.ebi.ac.uk/vol1/ERR1.fastq.gz"}
    client = FakeClient([row], failed={"ERR3": "ConnectionError: reset"})
    ad = EnaReadsAdapter(client=client)
    ad.configure({}, Path("/tmp/_x"))
    res = ad.lookup_accessions(["ERR1", "ERR2", "ERR3"], SearchQuery(data_types=["raw_reads"]))
    assert [r.accession for r in res.found] == ["ERR1"] and res.found[0].repository == "ENA"
    assert res.not_found == {"ERR2"} and res.failed == {"ERR3": "ConnectionError: reset"}
    assert client.asked == [("ENA", ["ERR1", "ERR2", "ERR3"])]


class FakeDdbjRun:
    def __init__(self, entries, blocked=False):
        self.entries, self.blocked, self.calls = entries, blocked, 0

    def run(self, acc):
        self.calls += 1
        if self.blocked:
            raise DdbjError("HTTPError: 403 forbidden")
        return self.entries.get(acc)

    def biosample(self, acc):
        return {}


def test_ddbj_blocked_host_is_could_not_check_and_stops_asking():
    ad = DdbjReadsAdapter(ddbj_client=FakeDdbjRun({}, blocked=True))
    ad.configure({}, Path("/tmp/_x"))
    accs = [f"DRR{i}" for i in range(10)]
    res = ad.lookup_accessions(accs, SearchQuery(data_types=["raw_reads"]))
    assert res.not_found == set() and set(res.failed) == set(accs)
    assert ad._ddbj.calls == 3                                     # gave up after three consecutive failures


def test_ddbj_404_is_not_found_but_other_errors_are_not():
    entry = normalize_run({"identifier": "DRR1", "organism": {"name": "A. baumannii", "identifier": "470"}})
    ad = DdbjReadsAdapter(ddbj_client=FakeDdbjRun({"DRR1": entry}))
    ad.configure({}, Path("/tmp/_x"))
    res = ad.lookup_accessions(["DRR1", "DRR2"], SearchQuery(data_types=["raw_reads"]))
    assert [r.accession for r in res.found] == ["DRR1"] and res.not_found == {"DRR2"} and res.failed == {}


def test_ddbj_client_run_maps_404_to_none_and_other_failures_to_errors():
    import requests

    class Http:
        def __init__(self, status): self.status = status
        def get_json(self, url, params=None):
            r = requests.Response(); r.status_code = self.status
            raise requests.HTTPError(f"HTTP {self.status}", response=r)
    assert DdbjClient(http=Http(404)).run("DRR1") is None
    with pytest.raises(DdbjError):
        DdbjClient(http=Http(403)).run("DRR1")


def test_client_lookup_runs_reports_a_failed_batch_as_failed_not_as_missing():
    from modules.discovery import SequenceRepositoryClient
    c = SequenceRepositoryClient()
    header = "run_accession\tsample_accession\tstudy_accession\ttax_id\tscientific_name\n"

    class R:
        def __init__(self, text): self.text = text

    def get(url, params):
        if "ERR2" in params.get("query", "") and params["result"] == "read_run":
            raise ConnectionError("proxy reset")
        if params["result"] == "read_run":
            return R(header + "ERR1\tSAMEA1\tPRJEB1\t470\tAcinetobacter baumannii\n")
        return R("sample_accession\n")
    c._get = get
    ok = c.lookup_runs("ENA", ["ERR1", "ERR9"], 40)
    assert [r["run_accession"] for r in ok["rows"]] == ["ERR1"] and ok["failed"] == {}
    bad = c.lookup_runs("ENA", ["ERR2", "ERR3"], 40)
    assert bad["rows"] == [] and set(bad["failed"]) == {"ERR2", "ERR3"} and "proxy reset" in bad["failed"]["ERR2"]


# ---------------------------------------------------------------- expanded discovery

# ---------------------------------------------------------------- fake taxonomy (offline; mirrors NCBI Taxonomy's shape)
_TAXA = {"470": ("Acinetobacter baumannii", ["131567", "469", "470"]),
         "1310613": ("Acinetobacter baumannii strain X", ["131567", "469", "470", "1310613"]),     # descendant of 470
         "469": ("Acinetobacter", ["131567", "469"]),                                              # ancestor of 470
         "48296": ("Acinetobacter pittii", ["131567", "469", "48296"])}                            # sibling species: unrelated


def fake_resolver(taxa=None, fail=False):
    from modules.adapters.taxonomy import TaxonomyResolver
    table = taxa or _TAXA

    def fetch(ids):
        if fail:
            raise ConnectionError("taxonomy service unreachable")
        return {i: {"name": table[i][0], "rank": "", "lineage": table[i][1]} for i in ids if i in table}
    return TaxonomyResolver(fetch, lambda names: {n: 470 for n in names if n == "Acinetobacter baumannii"})


@pytest.fixture(autouse=True)
def offline_taxonomy(monkeypatch):
    """Expansion tests never reach NCBI Taxonomy: a fixed hierarchy stands in for it."""
    from modules.adapters import taxonomy
    monkeypatch.setattr(taxonomy, "build_resolver", lambda cfg, out: fake_resolver())

def test_classification_never_confirms_missing_or_conflicting_organism_or_geography():
    q = SearchQuery(taxids=[470], names=["Acinetobacter baumannii"], countries=["Kenya", "Uganda"], data_types=["raw_reads"])
    r, anc = fake_resolver(), ["470"]
    assert classify(rec("ENA", "A"), q, r, anc)[0] == "confirmed"
    assert classify(rec("ENA", "A", country=""), q, r, anc)[0] == "unconfirmed_missing_metadata"
    assert classify(rec("ENA", "A", taxid=""), q, r, anc)[0] == "unconfirmed_missing_metadata"
    status, why = classify(rec("ENA", "A", country="Egypt"), q, r, anc)
    assert status == "conflicting_metadata" and "Egypt" in why
    status, why = classify(rec("ENA", "A", taxid="48296"), q, r, anc)       # both lineages known, neither contains the other
    assert status == "conflicting_metadata" and "not the queried taxon or one of its descendants" in why
    assert classify(rec("ENA", "A", taxid="48296", country=""), q, r, anc)[0] == "conflicting_metadata"   # conflict outranks missing
    dated = SearchQuery(taxids=[470], collection_start="2020-01-01", collection_end="2020-12-31", data_types=["raw_reads"])
    assert classify(rec("ENA", "A"), dated, r, anc)[0] == "outside_filters"                              # 2019-05 is outside 2020
    nodate = rec("ENA", "A"); nodate.collection_date = ""
    assert classify(nodate, dated, r, anc)[0] == "unconfirmed_missing_metadata"


def test_a_descendant_taxon_is_not_a_conflict_with_its_parent_taxon():
    q = SearchQuery(taxids=[470], countries=["Kenya"], data_types=["raw_reads"])
    r = fake_resolver()
    status, why = classify(rec("ENA", "A", taxid="1310613"), q, r, ["470"])
    assert status == "confirmed" and "descendant taxon" in why
    # a query for the genus accepts every species below it, including the sibling that is a conflict for the species query
    genus = SearchQuery(taxids=[469], countries=["Kenya"], data_types=["raw_reads"])
    assert classify(rec("ENA", "A", taxid="48296"), genus, r, ["469"])[0] == "confirmed"
    assert classify(rec("ENA", "A", taxid="470"), genus, r, ["469"])[0] == "confirmed"


def test_a_broader_taxon_than_the_query_is_unconfirmed_not_conflicting():
    q = SearchQuery(taxids=[470], countries=["Kenya"], data_types=["raw_reads"])
    status, why = classify(rec("ENA", "A", taxid="469"), q, fake_resolver(), ["470"])
    assert status == "unconfirmed_broader_taxon" and "broader" in why


def test_unavailable_taxonomy_gives_an_explicit_unverified_status_never_a_conflict():
    q = SearchQuery(taxids=[470], countries=["Kenya"], data_types=["raw_reads"])
    status, why = classify(rec("ENA", "A", taxid="48296"), q)                               # no resolver at all
    assert status == "taxonomy_relationship_unverified" and "no taxonomy hierarchy" in why
    down = fake_resolver(fail=True)
    status, why = classify(rec("ENA", "A", taxid="1310613"), q, down, ["470"])              # service down: even a true descendant stays unverified
    assert status == "taxonomy_relationship_unverified" and "ConnectionError" in why
    assert down.unresolved and not down.cache                                               # failures are never cached as 'absent'
    unknown = fake_resolver()
    assert classify(rec("ENA", "A", taxid="99999999"), q, unknown, ["470"])[0] == "taxonomy_relationship_unverified"
    # a real country conflict still wins over an unverifiable organism
    assert classify(rec("ENA", "A", taxid="48296", country="Egypt"), q)[0] == "conflicting_metadata"


def test_taxonomy_cache_survives_a_new_run_and_is_not_refetched(tmp_path):
    from modules.adapters.taxonomy import TaxonomyResolver
    calls = []

    def fetch(ids):
        calls.append(list(ids))
        return {i: {"name": "x", "rank": "", "lineage": ["131567", "469", i]} for i in ids}
    cache = tmp_path / "taxonomy_cache.json"
    a = TaxonomyResolver(fetch, None, cache)
    assert a.relationship("48296", ["470"]) in ("unrelated", None) and len(calls) >= 1
    n = len(calls)
    b = TaxonomyResolver(fetch, None, cache)
    b.relationship("48296", ["470"])
    assert len(calls) == n                                                                  # served from the cache file


def _expansion_world():
    seed = rec("ENA", "R1", sample="SAMN1", project="PRJNA1", url="u1")
    expansion = {
        "PRJNA1": [rec("ENA", "R2", sample="SAMN2", url="u2"),                       # confirmed
                   rec("ENA", "R3", sample="SAMN3", country="", url="u3"),           # missing country
                   rec("ENA", "R4", sample="SAMN4", country="Egypt", url="u4"),      # conflicting country
                   rec("ENA", "R5", sample="SAMN5", taxid="48296", url="u5")],       # conflicting organism
        "SAMN1": [rec("ENA", "R6", sample="SAMN1", url="u6"),                        # another run of the seed's BioSample
                  rec("ENA", "R7", sample="SAMN1", url="u7")],
    }
    return seed, expansion


def test_expanded_discovery_is_off_by_default(monkeypatch, tmp_path):
    seed, expansion = _expansion_world()
    ena_cls = fake("ena", [seed], expansion=expansion)
    install(monkeypatch, {"ena": ena_cls})
    assert workflow.run(cfg(tmp_path), metadata_only=True) == 0
    assert ena_cls.calls["expand"] == []
    assert [r["accession"] for r in metadata(tmp_path)] == ["R1"]
    assert summary(tmp_path)["expanded_discovery"]["enabled"] is False


def test_expanded_discovery_keeps_provenance_and_classifies_without_auto_confirming(monkeypatch, tmp_path):
    DOWNLOADED.clear()
    seed, expansion = _expansion_world()
    install(monkeypatch, {"ena": fake("ena", [seed], expansion=expansion)})
    c = cfg(tmp_path, expanded_discovery={"enabled": True})
    assert workflow.run(c, metadata_only=True) == 0
    rows = {r["accession"]: r for r in metadata(tmp_path)}
    assert rows["R1"]["discovery_method"] == "query" and rows["R1"]["match_status"] == ""
    assert (rows["R2"]["discovery_method"], rows["R2"]["match_status"]) == ("bioproject_expansion", "confirmed")
    assert rows["R3"]["match_status"] == "unconfirmed_missing_metadata" and "country missing" in rows["R3"]["match_detail"]
    assert rows["R4"]["match_status"] == "conflicting_metadata" and "Egypt" in rows["R4"]["match_detail"]
    assert rows["R5"]["match_status"] == "conflicting_metadata" and "NCBI Taxonomy" in rows["R5"]["match_detail"]
    assert "PRJNA1" in rows["R2"]["discovery_detail"] and "R1" in rows["R2"]["discovery_detail"]
    ex = summary(tmp_path)["expanded_discovery"]
    assert ex["expanded_records_by_match_status"] == {"confirmed": 3, "conflicting_metadata": 2, "unconfirmed_missing_metadata": 1}
    assert "NOT confirmed" in ex["statement"]


def test_multiple_runs_of_one_biosample_stay_separate_runs_after_expansion(monkeypatch, tmp_path):
    seed, expansion = _expansion_world()
    install(monkeypatch, {"ena": fake("ena", [seed], expansion=expansion)})
    assert workflow.run(cfg(tmp_path, expanded_discovery={"enabled": True, "scope": ["biosample"]}), metadata_only=True) == 0
    rows = {r["accession"]: r for r in metadata(tmp_path)}
    assert set(rows) == {"R1", "R6", "R7"} and {r["biosample_accession"] for r in rows.values()} == {"SAMN1"}
    assert all(r["duplicate_group_id"] == "" for r in rows.values())             # different runs: never grouped
    assert rows["R6"]["discovery_method"] == "biosample_expansion"


def test_unconfirmed_expansion_records_are_listed_but_not_downloaded_unless_requested(monkeypatch, tmp_path):
    DOWNLOADED.clear()
    seed, expansion = _expansion_world()
    install(monkeypatch, {"ena": fake("ena", [seed], expansion=expansion)})
    c = cfg(tmp_path, expanded_discovery={"enabled": True, "scope": ["bioproject"]})
    assert workflow.run(c, yes=True) == 0
    assert sorted(a for _, a in DOWNLOADED) == ["R1", "R2"]
    status = {r["accession"]: r["download_status"] for r in metadata(tmp_path)}
    assert status["R3"] == status["R4"] == status["R5"] == "NOT_DOWNLOADED_UNCONFIRMED"
    DOWNLOADED.clear()
    c2 = cfg(tmp_path / "all", expanded_discovery={"enabled": True, "scope": ["bioproject"], "download": "all"})
    assert workflow.run(c2, yes=True) == 0
    assert sorted(a for _, a in DOWNLOADED) == ["R1", "R2", "R3", "R4", "R5"]


def test_expansion_of_an_unavailable_repository_is_reported_not_hidden(monkeypatch, tmp_path):
    seed, _ = _expansion_world()
    install(monkeypatch, {"ena": fake("ena", [seed]), "ncbi_sra": fake("ncbi_sra", unavailable="HTTP 429")})
    c = cfg(tmp_path, expanded_discovery={"enabled": True})
    assert workflow.run(c, metadata_only=True) == 0
    ex = summary(tmp_path)["expanded_discovery"]
    assert ex["per_target"]["ncbi_sra"]["error"].startswith("ConnectionError") and "could not be expanded" in ex["statement"]


def test_expansion_never_overwrites_a_record_the_query_found(monkeypatch, tmp_path):
    seed = rec("ENA", "R1", url="u1")
    again = rec("ENA", "R1", country="", url="u1")             # the same run returned by the expansion with poorer metadata
    install(monkeypatch, {"ena": fake("ena", [seed], expansion={"PRJNA1": [again]})})
    assert workflow.run(cfg(tmp_path, expanded_discovery={"enabled": True}), metadata_only=True) == 0
    only = metadata(tmp_path)
    assert len(only) == 1 and only[0]["discovery_method"] == "query" and only[0]["country"] == "Kenya"


def test_expansion_with_unreachable_taxonomy_reports_unverified_organisms_not_conflicts(monkeypatch, tmp_path):
    from modules.adapters import taxonomy
    monkeypatch.setattr(taxonomy, "build_resolver", lambda cfg, out: fake_resolver(fail=True))
    seed, expansion = _expansion_world()
    install(monkeypatch, {"ena": fake("ena", [seed], expansion=expansion)})
    assert workflow.run(cfg(tmp_path, expanded_discovery={"enabled": True, "scope": ["bioproject"]}), metadata_only=True) == 0
    rows = {r["accession"]: r for r in metadata(tmp_path)}
    assert rows["R5"]["match_status"] == "taxonomy_relationship_unverified"
    assert rows["R4"]["match_status"] == "conflicting_metadata"                              # the country conflict needs no taxonomy
    assert rows["R2"]["match_status"] == "confirmed"                                          # same TaxID as the query
    counts = summary(tmp_path)["expanded_discovery"]["expanded_records_by_match_status"]
    assert counts.get("taxonomy_relationship_unverified") == 1


def test_descendant_taxon_from_expansion_is_retained_as_confirmed_with_a_note(monkeypatch, tmp_path):
    seed = rec("ENA", "R1", sample="SAMN1", project="PRJNA1", url="u1")
    strain = rec("ENA", "R2", sample="SAMN2", taxid="1310613", url="u2")
    install(monkeypatch, {"ena": fake("ena", [seed], expansion={"PRJNA1": [strain]})})
    assert workflow.run(cfg(tmp_path, expanded_discovery={"enabled": True, "scope": ["bioproject"]}), metadata_only=True) == 0
    row = {r["accession"]: r for r in metadata(tmp_path)}["R2"]
    assert row["match_status"] == "confirmed" and "descendant taxon" in row["match_detail"]


# ---------------------------------------------------------------- expanded discovery: caps are transparent
def _ena_client(runs_by_field):
    """Client whose ENA portal is scripted: runs_by_field = {("study_accession","PRJ1"): [run accessions...], ...}."""
    from modules.discovery import SequenceRepositoryClient
    c = SequenceRepositoryClient()
    c.enrich_ena_records = lambda records, size=None: records
    seen = {"search": [], "count": []}

    class R:
        def __init__(self, text): self.text = text

    def get(url, params):
        field = "study_accession" if "study_accession" in params["query"] else "sample_accession"
        accs = [a for a in __import__("re").findall(r'"([^"]+)"', params["query"])]
        if url.endswith("/count"):
            seen["count"].append(accs)
            return R(str(len(runs_by_field.get((field, accs[0]), []))))
        seen["search"].append((accs, params["limit"]))
        header = "run_accession\tsample_accession\tstudy_accession\ttax_id\tscientific_name\n"
        lines = []
        for a in accs:
            for run in runs_by_field.get((field, a), []):
                sample = a if field == "sample_accession" else "SAMEA" + run
                project = a if field == "study_accession" else "PRJX"
                lines.append(f"{run}\t{sample}\t{project}\t470\tAcinetobacter baumannii")
        return R(header + "\n".join(lines[:int(params["limit"])]) + "\n")
    c._get = get
    c.seen = seen
    return c


def test_expand_runs_reports_total_retrieved_retained_excluded_and_pagination_for_a_capped_project():
    c = _ena_client({("study_accession", "PRJBIG"): [f"ERR{i}" for i in range(10)],
                     ("study_accession", "PRJSMALL"): ["ERR100", "ERR101"]})
    out = c.expand_runs("ENA", "bioproject", ["PRJBIG", "PRJSMALL"], max_runs=4)
    big, small = out["stats"]["PRJBIG"], out["stats"]["PRJSMALL"]
    assert big["reported_total"] == 10 and big["retained"] == 4 and big["excluded_by_cap"] == 6
    assert big["pagination_complete"] is False and big["retrieved"] >= 4
    assert small == {"reported_total": 2, "retrieved": 2, "retained": 2, "excluded_by_cap": 0, "pagination_complete": True}
    assert set(out["truncated"]) == {"PRJBIG"} and len(out["rows"]) == 4 + 2


def test_a_project_exactly_at_the_cap_is_not_reported_as_truncated():
    c = _ena_client({("study_accession", "PRJ4"): [f"ERR{i}" for i in range(4)]})
    out = c.expand_runs("ENA", "bioproject", ["PRJ4"], max_runs=4)
    assert out["truncated"] == {} and out["stats"]["PRJ4"]["excluded_by_cap"] == 0 and out["stats"]["PRJ4"]["pagination_complete"]


def test_biosample_batch_over_the_cap_is_split_to_name_the_sample_responsible():
    c = _ena_client({("sample_accession", "SAMN_A"): ["ERR1"], ("sample_accession", "SAMN_B"): [f"ERR{i}" for i in range(20, 30)]})
    out = c.expand_runs("ENA", "biosample", ["SAMN_A", "SAMN_B"], max_runs=3, batch_size=20)
    assert set(out["truncated"]) == {"SAMN_B"}                      # SAMN_A is not blamed for SAMN_B's volume
    assert out["stats"]["SAMN_A"]["pagination_complete"] and out["stats"]["SAMN_B"]["excluded_by_cap"] == 7


def test_unknown_repository_total_is_reported_as_unknown_not_as_zero():
    c = _ena_client({("study_accession", "PRJBIG"): [f"ERR{i}" for i in range(9)]})
    c._ena_count = lambda field, accession: None                    # the count endpoint fails
    st = c.expand_runs("ENA", "bioproject", ["PRJBIG"], max_runs=3)["stats"]["PRJBIG"]
    assert st["reported_total"] is None and st["excluded_by_cap"] is None and st["pagination_complete"] is False


def _capped_adapter(truncated=True, failed=False):
    seed = rec("ENA", "R1", sample="SAMN1", project="PRJBIG", url="u1")
    runs = [rec("ENA", f"X{i}", sample=f"SAMN{i + 10}", project="PRJBIG", url=f"u{i}") for i in range(3)]
    stats = {"PRJBIG": {"reported_total": 50, "retrieved": 4, "retained": 3, "excluded_by_cap": 47, "pagination_complete": False}} \
        if truncated else {"PRJBIG": {"reported_total": 3, "retrieved": 3, "retained": 3, "excluded_by_cap": 0, "pagination_complete": True}}

    base = fake("ena", [seed])

    class A(base):
        def expand_accessions(self, kind, accessions, query, max_runs):
            out = LookupResult()
            if kind != "bioproject":
                return out
            out.found.extend(runs)
            out.stats = dict(stats)
            if truncated:
                out.truncated = {"PRJBIG": stats["PRJBIG"]}
            if failed:
                out.failed = {"PRJOTHER": "HTTP 500"}
            return out
    A.name = "ena"
    return A


def test_a_capped_expansion_is_never_reported_as_exhaustive_and_names_the_responsible_project(monkeypatch, tmp_path):
    install(monkeypatch, {"ena": _capped_adapter(True)})
    c = cfg(tmp_path, expanded_discovery={"enabled": True, "scope": ["bioproject"], "max_runs": 3})
    assert workflow.run(c, metadata_only=True) == 0
    s = summary(tmp_path)
    ex = s["expanded_discovery"]
    assert ex["exhaustive"] is False and "NOT EXHAUSTIVE" in ex["statement"] and "PRJBIG" in ex["statement"]
    assert ex["run_counts"]["reported_total"] == 50 and ex["run_counts"]["retained"] == 3 and ex["run_counts"]["excluded_by_cap"] == 47
    assert ex["limits_per_accession"]["ena"]["bioproject"]["PRJBIG"]["pagination_complete"] is False
    assert s["completeness"]["expanded_discovery_exhaustive"] is False
    assert "EXPANDED DISCOVERY IS NOT EXHAUSTIVE" in s["completeness"]["statement"]
    # the retained records carry the cap in their own provenance
    detail = {r["accession"]: r["discovery_detail"] for r in metadata(tmp_path)}["X0"]
    assert "cut at max_runs=3" in detail and "50" in detail


def test_an_uncapped_expansion_with_complete_pagination_is_reported_as_exhaustive(monkeypatch, tmp_path):
    install(monkeypatch, {"ena": _capped_adapter(False)})
    assert workflow.run(cfg(tmp_path, expanded_discovery={"enabled": True, "scope": ["bioproject"]}), metadata_only=True) == 0
    ex = summary(tmp_path)["expanded_discovery"]
    assert ex["exhaustive"] is True and ex["run_counts"]["excluded_by_cap"] == 0 and "exhaustive" in ex["statement"]


def test_a_failed_expansion_is_not_exhaustive_either(monkeypatch, tmp_path):
    install(monkeypatch, {"ena": _capped_adapter(False, failed=True)})
    assert workflow.run(cfg(tmp_path, expanded_discovery={"enabled": True, "scope": ["bioproject"]}), metadata_only=True) == 0
    ex = summary(tmp_path)["expanded_discovery"]
    assert ex["exhaustive"] is False and "could not be expanded" in ex["statement"]


# ---------------------------------------------------------------- reconciliation efficiency
def _rows(n):
    return [rec("ENA", f"R{i}", sample=f"SAMN{i}", url=f"ftp://x/R{i}.fastq.gz") for i in range(n)]


def test_a_second_run_on_the_same_output_is_served_from_the_cache_and_sends_no_lookups(monkeypatch, tmp_path):
    runs = _rows(5)
    first_ncbi = fake("ncbi_sra", catalog={"R1": rec("NCBI_SRA", "R1")})
    install(monkeypatch, {"ena": fake("ena", runs), "ncbi_sra": first_ncbi})
    assert workflow.run(cfg(tmp_path), metadata_only=True) == 0
    assert sum(len(c) for c in first_ncbi.calls["lookup"]) == 5
    second_ncbi = fake("ncbi_sra", catalog={"R1": rec("NCBI_SRA", "R1")})
    install(monkeypatch, {"ena": fake("ena", runs), "ncbi_sra": second_ncbi})
    assert workflow.run(cfg(tmp_path), metadata_only=True) == 0
    assert second_ncbi.calls["lookup"] == []                                  # nothing asked again
    t = summary(tmp_path)["reconciliation"]
    assert t["served_from_cache"] == 5 and t["lookups_sent"] == 0
    rows = {r["source_accession"]: r["status"] for r in table(tmp_path)}
    assert rows["R1"] == "found" and rows["R0"] == "not_found"
    assert any(r["accession"] == "R1" and r["repository"] == "NCBI_SRA" for r in metadata(tmp_path))   # the found copy is still in scope


def test_not_found_answers_expire_but_could_not_check_is_never_cached(monkeypatch, tmp_path):
    runs = _rows(2)
    install(monkeypatch, {"ena": fake("ena", runs), "ncbi_sra": fake("ncbi_sra"), "ddbj": fake("ddbj", unavailable="blocked")})
    assert workflow.run(cfg(tmp_path, ("ena", "ncbi_sra", "ddbj")), metadata_only=True) == 0
    again_ncbi, again_ddbj = fake("ncbi_sra"), fake("ddbj", unavailable="blocked")
    install(monkeypatch, {"ena": fake("ena", runs), "ncbi_sra": again_ncbi, "ddbj": again_ddbj})
    assert workflow.run(cfg(tmp_path, ("ena", "ncbi_sra", "ddbj")), metadata_only=True) == 0
    assert again_ncbi.calls["lookup"] == []                                   # not_found, still fresh
    assert sum(len(c) for c in again_ddbj.calls["lookup"]) == 2               # could_not_check: asked again
    expired = fake("ncbi_sra")
    install(monkeypatch, {"ena": fake("ena", runs), "ncbi_sra": expired, "ddbj": fake("ddbj", unavailable="blocked")})
    c = cfg(tmp_path, ("ena", "ncbi_sra", "ddbj"), reconciliation={"cache_days": 0})
    assert workflow.run(c, metadata_only=True) == 0
    assert sum(len(x) for x in expired.calls["lookup"]) == 2                  # cache_days=0: everything is re-asked


def test_lookups_are_chunked_and_a_failing_chunk_does_not_lose_earlier_results(monkeypatch, tmp_path):
    runs = _rows(6)
    ncbi = fake("ncbi_sra", catalog={"R0": rec("NCBI_SRA", "R0"), "R5": rec("NCBI_SRA", "R5")})
    orig_cls = ncbi

    class Flaky(orig_cls):
        def lookup_accessions(self, accessions, query):
            if "R4" in accessions or "R5" in accessions:
                orig_cls.calls["lookup"].append(list(accessions))
                raise ConnectionError("HTTP 500")
            return super().lookup_accessions(accessions, query)
    Flaky.name = "ncbi_sra"
    Flaky.calls = orig_cls.calls
    install(monkeypatch, {"ena": fake("ena", runs), "ncbi_sra": Flaky})
    c = cfg(tmp_path, reconciliation={"chunk_size": 2, "max_failed_chunks": 5})
    assert workflow.run(c, metadata_only=True) == 0
    assert [len(x) for x in Flaky.calls["lookup"]] == [2, 2, 2]               # three chunks of two
    rows = {r["source_accession"]: r["status"] for r in table(tmp_path)}
    assert rows["R0"] == "found" and rows["R1"] == rows["R2"] == rows["R3"] == "not_found"
    assert rows["R4"] == rows["R5"] == "could_not_check"                      # the failed chunk is NOT 'not_found'
    s = summary(tmp_path)["reconciliation"]
    assert s["complete"] is False and "RECONCILIATION INCOMPLETE" in s["statement"]
    assert any(r["accession"] == "R0" and r["repository"] == "NCBI_SRA" for r in metadata(tmp_path))


def test_reconciliation_stops_asking_a_repository_that_keeps_failing(monkeypatch, tmp_path):
    runs = _rows(10)
    down = fake("ncbi_sra", unavailable="HTTP 503")
    install(monkeypatch, {"ena": fake("ena", runs), "ncbi_sra": down})
    c = cfg(tmp_path, reconciliation={"chunk_size": 2, "max_failed_chunks": 2})
    assert workflow.run(c, metadata_only=True) == 0
    assert len(down.calls["lookup"]) == 2                                     # 2 failed chunks, then it stops asking
    rows = [r["status"] for r in table(tmp_path)]
    assert rows == ["could_not_check"] * 10
    s = summary(tmp_path)["reconciliation"]
    assert s["complete"] is False and s["incomplete_reason"]


def test_a_clean_reconciliation_is_reported_complete(monkeypatch, tmp_path):
    install(monkeypatch, {"ena": fake("ena", _rows(3)), "ncbi_sra": fake("ncbi_sra")})
    assert workflow.run(cfg(tmp_path), metadata_only=True) == 0
    s = summary(tmp_path)
    assert s["reconciliation"]["complete"] is True and s["completeness"]["reconciliation_complete"] is True
    assert "RECONCILIATION INCOMPLETE" not in s["completeness"]["statement"]


def test_incomplete_reconciliation_is_stated_in_the_overall_completeness_statement(monkeypatch, tmp_path):
    install(monkeypatch, {"ena": fake("ena", _rows(3)), "ncbi_sra": fake("ncbi_sra", unavailable="HTTP 429")})
    assert workflow.run(cfg(tmp_path), metadata_only=True) == 0
    s = summary(tmp_path)
    assert s["completeness"]["reconciliation_complete"] is False
    assert "RECONCILIATION INCOMPLETE" in s["completeness"]["statement"]


def test_real_lookups_are_batched_paced_and_retry_after_a_429_using_the_clients_own_get(monkeypatch):
    """Exercises the real `_get` (only the HTTP session is scripted): batching, per-provider pacing and Retry-After."""
    import requests
    from modules import discovery
    from modules.discovery import SequenceRepositoryClient
    c = SequenceRepositoryClient(retries=3)
    c.enrich_ena_records = lambda r, s=None: r
    sleeps, sent, state = [], [], {"n": 0}
    monkeypatch.setattr(discovery.time, "sleep", lambda t: sleeps.append(t))

    class Resp:
        def __init__(self, code, text="", headers=None):
            self.status_code, self.text, self.headers = code, text, headers or {}

        def raise_for_status(self):
            if self.status_code >= 400:
                raise requests.HTTPError(response=self)

        def close(self):
            pass

    def get(url, **kw):
        sent.append(kw["params"]["query"])
        state["n"] += 1
        if state["n"] == 1:
            return Resp(429, headers={"Retry-After": "7"})
        return Resp(200, "run_accession\tsample_accession\tstudy_accession\ttax_id\tscientific_name\n")
    c.session.get = get
    c.lookup_runs("ENA", [f"ERR{i}" for i in range(95)], 40)
    batches = [q for q in sent if "run_accession" in q]
    assert len(batches) == 4 and "ERR0" in batches[0]                              # 1st batch sent twice (429), then 2 more: 3 batches of <=40
    assert 7.0 in sleeps                                                           # the server's Retry-After was honoured
    assert max(q.count("ERR") for q in batches) <= 40




def test_nothing_to_reconcile_is_not_reported_as_an_incomplete_reconciliation(monkeypatch, tmp_path):
    """Live case 2026-12-23: ENA and DDBJ both found all 3 runs, so no run was in exactly one repository."""
    ddbj = [rec("DDBJ", f"R{i}", sample=f"SAMN{i}") for i in range(3)]
    install(monkeypatch, {"ena": fake("ena", _rows(3)), "ddbj": fake("ddbj", ddbj), "ncbi_sra": fake("ncbi_sra")})
    assert workflow.run(cfg(tmp_path, repositories=["ena", "ddbj"]), metadata_only=True) == 0
    s = summary(tmp_path)
    r = s["reconciliation"]
    assert r["complete"] is True and r["incomplete_reason"] == "" and r["lookups_sent"] == 0
    assert "Nothing to reconcile" in r["statement"] and s["completeness"]["reconciliation_complete"] is True
    assert "RECONCILIATION INCOMPLETE" not in s["completeness"]["statement"]

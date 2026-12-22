"""Offline tests for the universal genome/assembly retrieval layer. Live checks: RUN_LIVE=1 pytest -k live."""

import gzip
import json
import os
from pathlib import Path

import pytest
import requests

from modules.adapters.base import SearchQuery, active_filters, passes_local_filters
from modules.adapters.bvbrc import BvBrcAdapter
from modules.adapters.dates import in_interval, parse_date_interval
from modules.adapters.dedup import group_duplicates
from modules.adapters.http import HttpClient
from modules.adapters.ncbi_datasets import NcbiDatasetsAdapter
from modules.adapters.ncbi_virus import NcbiVirusAdapter
from modules.adapters.pathoplexus import PathoplexusAdapter
from modules.adapters.registry import get_adapter
from modules.adapters.schema import StandardRecord
from modules.adapters.validate import validate_fasta
from modules.geography import resolve_geography_selection


# ---------------------------------------------------------------- dates
@pytest.mark.parametrize("value,expected", [
    ("2019", ("2019-01-01", "2019-12-31")), ("2020-02", ("2020-02-01", "2020-02-29")),
    ("2021-03-04T10:00:00Z", ("2021-03-04", "2021-03-04")), ("2019-05/2019-07", ("2019-05-01", "2019-07-31")),
])
def test_partial_dates_become_intervals(value, expected):
    lo, hi = parse_date_interval(value)
    assert (lo.isoformat(), hi.isoformat()) == expected


@pytest.mark.parametrize("value", [None, "", "unknown", "Not collected", "2019-13-45", "garbage"])
def test_unusable_dates_are_none(value):
    assert parse_date_interval(value) is None


def test_interval_overlap_and_missing_policy():
    assert in_interval("2019", "2019-06-01", "2019-06-30")
    assert not in_interval("2018-12-31", "2019-01-01", None)
    assert not in_interval("unknown", "2019-01-01", None, missing="exclude")
    assert in_interval("unknown", "2019-01-01", None, missing="include")
    assert in_interval(None, None, None)


# ------------------------------------------------------------ geography
def test_geography_global_countries_continent_region():
    assert resolve_geography_selection({}) is None
    assert resolve_geography_selection({"scope": "global", "countries": ["Kenya"]}) is None
    assert resolve_geography_selection({"countries": ["Ethiopia", "kenya"]}) == ["Ethiopia", "Kenya"]
    assert "Kenya" in resolve_geography_selection({"continents": ["Africa"]})
    east = resolve_geography_selection({"regions": ["Eastern Africa"]})
    assert "Kenya" in east and "Nigeria" not in east
    assert "France" in resolve_geography_selection({"continent": "Europe"})
    with pytest.raises(ValueError):
        resolve_geography_selection({"regions": ["Atlantis"]})


# ---------------------------------------------------------------- query
def test_query_from_config_universal_and_legacy_keys():
    cfg = {"organism": {"names": ["Measles morbillivirus"]}, "geography": {"scope": "global"},
           "dates": {"collection_date": {"start": "2015-01-01", "end": "2026-12-18"}},
           "filters": {"min_genome_length": 10000, "submission_date_from": "2020-01-01"},
           "data_types": ["genome", "assembly"]}
    q = SearchQuery.from_config(cfg)
    assert q.countries is None and q.collection_start == "2015-01-01" and q.submission_start == "2020-01-01"
    assert set(active_filters(q)) == {"organism", "collection_date", "submission_date", "genome_length"}
    with pytest.raises(ValueError):
        SearchQuery.from_config({"data_types": ["nonsense"]})


def test_unknown_repository_is_rejected():
    with pytest.raises(ValueError, match="Unknown repository"):
        get_adapter("gisaid")


# ------------------------------------------------------- local filtering
def rec(**kw):
    base = dict(repository="X", accession="A1", data_type="genome", country="Kenya", collection_date="2020-05",
                genome_length=5000, host="Homo sapiens", sequencing_platform="Illumina NovaSeq")
    base.update(kw)
    return StandardRecord(**base)


def test_local_filters():
    q = SearchQuery(countries=["Kenya"], collection_start="2020-01-01", collection_end="2020-12-31",
                    min_genome_length=4000, hosts=["homo"], platforms=["illumina"])
    assert passes_local_filters(rec(), q)
    assert not passes_local_filters(rec(country=""), q)
    assert not passes_local_filters(rec(country="Uganda"), q)
    assert not passes_local_filters(rec(collection_date="2019"), q)
    assert not passes_local_filters(rec(genome_length=None), q)
    assert passes_local_filters(rec(country="Uganda"), q, skip={"geography"})


# ---------------------------------------------------------------- dedup
def test_dedup_groups_pairs_and_insdc_but_not_shared_biosample_alone():
    a = rec(repository="NCBI_Datasets", accession="GCF_1.1", assembly_accession="GCF_1.1", genbank_accession="GCA_1.1")
    b = rec(repository="NCBI_Datasets", accession="GCA_1.1", assembly_accession="GCA_1.1")
    c = rec(repository="NCBI_Virus", accession="PQ178862.2", genbank_accession="PQ178862.2")
    d = rec(repository="Pathoplexus", accession="PP_1.2", genbank_accession="PQ178862")
    e = rec(accession="E1", biosample_accession="SAMN1", genome_length=111)
    f = rec(accession="E2", biosample_accession="SAMN1", genome_length=222)
    g = rec(accession="E3", data_type="assembly", genbank_accession="PQ178862.2")
    records = [a, b, c, d, e, f, g]
    log = group_duplicates(records)
    assert a.duplicate_group_id == b.duplicate_group_id != ""
    assert c.duplicate_group_id == d.duplicate_group_id != ""
    assert a.duplicate_group_id != c.duplicate_group_id
    assert e.duplicate_group_id == f.duplicate_group_id == g.duplicate_group_id == ""
    assert len(records) == 7
    assert {r["decision"] for r in log} == {"preferred_representative", "duplicate_retained_with_provenance"}


def test_dedup_same_biosample_and_length():
    e, f = rec(accession="E1", biosample_accession="S1"), rec(accession="E2", biosample_accession="S1")
    group_duplicates([e, f])
    assert e.duplicate_group_id == f.duplicate_group_id and e.duplicate_basis == "biosample_length"


# ------------------------------------------------------------ validation
def test_validate_fasta(tmp_path: Path):
    good = tmp_path / "g.fa"; good.write_text(">s1\nACGTN\nAC\n>s2\nGG\n")
    r = validate_fasta(good)
    assert r["valid"] and r["n_sequences"] == 2 and r["total_length"] == 9
    gz = tmp_path / "g.fa.part"
    gz.write_bytes(gzip.compress(good.read_bytes()))
    assert validate_fasta(gz)["valid"]
    for name, text in {"empty.fa": "", "nohdr.fa": "ACGT\n", "badchar.fa": ">s\nAC!GT\n", "nosq.fa": ">s\n"}.items():
        (tmp_path / name).write_text(text)
        assert not validate_fasta(tmp_path / name)["valid"], name
    trunc = tmp_path / "t.fa.gz"; trunc.write_bytes(gzip.compress(b">s\n" + b"ACGT\n" * 1000)[:-20])
    assert not validate_fasta(trunc)["valid"]


# ------------------------------------------------------------------ http
class FakeResponse:
    def __init__(self, status=200, body=b"", headers=None):
        self.status_code, self._body, self.headers = status, body, headers or {}
    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"HTTP {self.status_code}", response=self)
    def json(self):
        return json.loads(self._body)
    def iter_content(self, n):
        yield self._body
    def __enter__(self): return self
    def __exit__(self, *a): return False


def test_request_retries_transient_then_succeeds_and_honours_retry_after():
    sleeps, calls = [], []
    client = HttpClient(retries=3, backoff_initial=1, sleep=sleeps.append)
    seq = [FakeResponse(429, headers={"Retry-After": "7"}), FakeResponse(503), FakeResponse(200, b'{"ok": 1}')]
    client.session.request = lambda *a, **k: calls.append(1) or seq[len(calls) - 1]
    assert client.get_json("http://x") == {"ok": 1}
    assert sleeps == [7.0, 2.0]


def test_request_does_not_retry_404_and_surfaces_it():
    client = HttpClient(retries=3, sleep=lambda s: None)
    client.session.request = lambda *a, **k: FakeResponse(404)
    with pytest.raises(requests.HTTPError):
        client.request("GET", "http://x")


def test_download_resumes_and_verifies_checksum(tmp_path: Path):
    import hashlib
    data = b"ACGT" * 1000
    dest = tmp_path / "f.bin"
    (tmp_path / "f.bin.part").write_bytes(data[:1500])
    seen = {}
    def fake_get(url, params=None, headers=None, stream=None, timeout=None):
        seen["range"] = (headers or {}).get("Range")
        return FakeResponse(206, data[1500:])
    client = HttpClient(sleep=lambda s: None)
    client.session.get = fake_get
    out = client.download("http://x", dest, expected_size=len(data), expected_md5=hashlib.md5(data).hexdigest())
    assert seen["range"] == "bytes=1500-" and out.read_bytes() == data and not (tmp_path / "f.bin.part").exists()
    client.session.get = lambda *a, **k: pytest.fail("must not re-download a verified file")
    client.download("http://x", dest, expected_size=len(data))


def test_download_corrupt_file_is_quarantined_not_accepted(tmp_path: Path):
    client = HttpClient(sleep=lambda s: None)
    client.session.get = lambda *a, **k: FakeResponse(200, b"short")
    with pytest.raises(OSError, match="Integrity"):
        client.download("http://x", tmp_path / "f.bin", expected_size=100)
    assert not (tmp_path / "f.bin").exists() and (tmp_path / "f.bin.part.corrupt").exists()


# ---------------------------------------------------- adapter parsing
NCBI_REPORT = {
    "accession": "GCF_000001.1", "organism": {"tax_id": 470, "organism_name": "Acinetobacter baumannii"},
    "assembly_info": {"assembly_level": "Complete Genome", "bioproject_accession": "PRJNA1", "release_date": "2024-01-02",
                      "sequencing_tech": "Oxford Nanopore", "biosample": {
                          "accession": "SAMN1", "geo_loc_name": "Kenya: Kisii", "collection_date": "2019-04", "host": "Homo sapiens",
                          "submission_date": "2020-01-01T00:00:00", "attributes": [{"name": "isolation_source", "value": "blood"}]}},
    "assembly_stats": {"total_sequence_length": "1000", "atgc_count": "990"},
}


def test_ncbi_datasets_record_parsing():
    r = NcbiDatasetsAdapter.to_record(NCBI_REPORT)
    assert (r.country, r.continent, r.data_type, r.genome_length) == ("Kenya", "Africa", "genome", 1000)
    assert r.isolation_source == "blood" and r.biosample_accession == "SAMN1" and abs(r.ambiguous_fraction - 0.01) < 1e-9
    assert r.raw_metadata["accession"] == "GCF_000001.1"


def test_ncbi_datasets_pagination_and_filters():
    pages = [{"reports": [NCBI_REPORT], "next_page_token": "T"}, {"reports": [dict(NCBI_REPORT, accession="GCF_2.1")]}]
    calls = []
    class Http:
        def request(self, method, url, params=None, **kw):
            calls.append(dict(params)); return FakeResponse(200, json.dumps(pages[len(calls) - 1]).encode())
    ad = NcbiDatasetsAdapter(http=Http())
    q = SearchQuery(taxids=[470], countries=["Kenya"], refseq_only=True, data_types=["genome"], submission_start="2024-01-01")
    out = list(ad.search(q))
    assert [r.accession for r in out] == ["GCF_000001.1", "GCF_2.1"] and "page_token" in calls[1]
    assert calls[0]["filters.assembly_source"] == "refseq" and calls[0]["filters.assembly_level"] == ["complete_genome", "chromosome"]
    assert calls[0]["filters.first_release_date"].startswith("2024-01-01")
    with pytest.raises(ValueError):
        list(NcbiDatasetsAdapter(http=Http()).search(SearchQuery()))


def test_ncbi_virus_geo_terms_collapse_full_continent():
    from modules.geography import countries_for_continent
    assert NcbiVirusAdapter._geo_terms(None) == [None]
    assert NcbiVirusAdapter._geo_terms(countries_for_continent("Africa")) == ["Africa"]
    assert NcbiVirusAdapter._geo_terms(["Kenya", "Peru"]) == ["Kenya", "Peru"]


def test_pathoplexus_organism_resolution_and_filter_body():
    registry = {"mpox": {"taxids": [10244], "aliases": ["monkeypox virus"]}, "measles": {"taxids": [11234], "aliases": []}}
    ad = PathoplexusAdapter(http=object(), registry=registry)
    ad._fields["mpox"] = {"sampleCollectionDateRangeUpper", "sampleCollectionDateRangeLower", "length", "completeness"}
    assert ad.resolve_organisms(SearchQuery(names=["Monkeypox virus"])) == ["mpox"]
    assert ad.resolve_organisms(SearchQuery(taxids=[11234])) == ["measles"]
    assert ad.resolve_organisms(SearchQuery(names=["Klebsiella pneumoniae"])) == []
    assert ad.resolve_organisms(SearchQuery(all_organisms=True)) == ["mpox", "measles"]
    body = ad._filter_body("mpox", SearchQuery(collection_start="2020-01-01", collection_end="2021-01-01", min_genome_length=100))
    assert body["dataUseTerms"] == "OPEN" and body["versionStatus"] == "LATEST_VERSION"
    assert body["sampleCollectionDateRangeUpperFrom"] == "2020-01-01" and body["lengthFrom"] == 100
    assert "dataUseTerms" not in ad._filter_body("mpox", SearchQuery(include_restricted=True))
    # an organism whose schema lacks a field: filter falls back to local instead of causing HTTP 400
    ad._fields["measles"] = {"length"}
    body = ad._filter_body("measles", SearchQuery(collection_start="2020-01-01", min_genome_length=100))
    assert "sampleCollectionDateRangeUpperFrom" not in body and body["lengthFrom"] == 100 and "measles" in ad.local_fallback


def test_pathoplexus_never_downloads_restricted_data(tmp_path: Path):
    r = rec(repository="Pathoplexus", data_use_terms="RESTRICTED https://x")
    out = PathoplexusAdapter(http=object(), registry={}).download(r, tmp_path)
    assert out.download_status == "SKIPPED_RESTRICTED_DATA_USE_TERMS" and not list(tmp_path.iterdir())


def test_bvbrc_rql_construction():
    ad = BvBrcAdapter(http=object())
    q = SearchQuery(countries=["Cote d'Ivoire"], collection_start="2018-05-01", collection_end="2020-01-01", min_genome_length=1000)
    rql = ad._rql(q, [470])
    assert "eq(public,true)" in rql and "eq(taxon_lineage_ids,470)" in rql and "ge(collection_year,2018)" in rql
    assert "le(collection_year,2020)" in rql and "ge(genome_length,1000)" in rql and "isolation_country" in rql
    assert "isolation_country" not in ad._rql(SearchQuery(), [470])


@pytest.mark.skipif(not os.environ.get("RUN_LIVE"), reason="live network test; set RUN_LIVE=1")
def test_live_ncbi_phix_download_roundtrip(tmp_path):
    ad = NcbiDatasetsAdapter()
    r = next(ad.search(SearchQuery(taxids=[10847], refseq_only=True, data_types=["genome", "assembly"], max_results=1)))
    out = ad.download(r, tmp_path)
    assert out.download_status == "DOWNLOADED" and out.file_size > 0


# ---------------------------------------------------------------- raw reads + fingerprints
from modules.adapters.fingerprint import canonical, fingerprint_fasta
from modules.adapters.reads import ReadsAdapter


def _row(run, sample="SAMEA1", layout="PAIRED", country="Kenya", **kw):
    row = {"run_accession": run, "sample_accession": sample, "biosample_accession": sample, "study_accession": "PRJEB1",
           "library_layout": layout, "sample_origin_country": country, "collection_date": "2022-05",
           "fastq_ftp": f"ftp.sra.ebi.ac.uk/vol1/{run}_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/{run}_2.fastq.gz",
           "fastq_bytes": "100;120", "instrument_platform": "ILLUMINA", "source_database": "ENA", "taxid": "470"}
    row.update(kw)
    return row


def test_reads_to_record_maps_standard_fields():
    rec = ReadsAdapter.to_record(_row("ERR1"))
    assert (rec.data_type, rec.accession, rec.sra_accession, rec.country) == ("raw_reads", "ERR1", "ERR1", "Kenya")
    assert rec.file_size == 220 and rec.sequencing_platform == "ILLUMINA" and rec.raw_metadata["library_layout"] == "PAIRED"


def test_reads_legacy_config_uses_same_universal_query():
    q = SearchQuery.from_config({"organism": {"taxids": [470]}, "geography": {"countries": ["Kenya"]},
                                 "data_types": ["raw_reads"], "search": {"library_strategy": ["WGS", "RNA-Seq"]},
                                 "dates": {"collection_date": {"start": "2020", "end": "2022-12"}}})
    ad = ReadsAdapter()
    ad.configure({"search": {"ena_lookup_batch_size": 40}}, Path("x"))
    cfg = ad.legacy_config(q)
    assert cfg["organism"]["taxids"] == [470] and cfg["geography"]["countries"] == ["Kenya"]
    assert cfg["search"]["library_strategies"] == ["WGS", "RNA-SEQ"]
    assert cfg["filters"]["collection_date_from"].startswith("2020")


class _FakeManager:
    def __init__(self, tmp): self.tmp = tmp
    def download_all(self, rows):
        out = []
        for r in rows:
            if r["run_accession"] == "ERR_BAD":
                out.append({"run_accession": "ERR_BAD", "status": "failed", "error": "HTTP 403", "paths": [], "checksums": []}); continue
            p = self.tmp / f"{r['run_accession']}.fastq.gz"; p.write_bytes(b"x" * 5)
            out.append({"run_accession": r["run_accession"], "status": "downloaded", "paths": [str(p)], "checksums": ["abc"]})
        return out


def test_reads_download_reports_failures_instead_of_hiding_them(tmp_path):
    ad = ReadsAdapter(manager_factory=lambda dest, db: _FakeManager(tmp_path))
    recs = [ReadsAdapter.to_record(_row("ERR_OK")), ReadsAdapter.to_record(_row("ERR_BAD"))]
    ad.download_many(recs, tmp_path)
    assert recs[0].download_status == "DOWNLOADED" and recs[0].checksum == "md5:abc"
    assert recs[1].download_status.startswith("FAILED") and "403" in recs[1].download_status


def test_reads_dedup_is_accession_or_checksum_only_never_metadata():
    a = ReadsAdapter.to_record(_row("ERR1")); b = ReadsAdapter.to_record(_row("ERR2"))   # same sample, country, date, layout
    group_duplicates([a, b], ["reads"])
    assert not a.duplicate_group_id and not b.duplicate_group_id
    c = ReadsAdapter.to_record(_row("ERR3")); d = ReadsAdapter.to_record(_row("ERR3", source_database="NCBI"))
    group_duplicates([c, d], ["ENA", "NCBI"])
    assert c.duplicate_group_id and c.duplicate_group_id == d.duplicate_group_id and c.preferred and not d.preferred
    e = ReadsAdapter.to_record(_row("ERR4")); f = ReadsAdapter.to_record(_row("ERR5"))
    e.checksum = f.checksum = "md5:same"; e.file_path = f.file_path = "p"
    group_duplicates([e, f], ["ENA"])
    assert e.duplicate_group_id == f.duplicate_group_id and e.duplicate_basis == "file_checksum"


def test_sequence_dedup_exact_normalized_and_nothing_deleted(tmp_path):
    seq = "ACGTACGTTTGACCA"
    rc = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    (tmp_path / "a.fa").write_text(f">one\n{seq}\n")
    (tmp_path / "b.fa").write_text(f">other header\n{seq[:6]}\n{seq[6:]}\n")        # wrapped differently
    (tmp_path / "c.fa").write_text(f">rc\n{rc.lower()}\n")                           # reverse complement, lower case
    (tmp_path / "d.fa").write_text(">diff\nACGTACGTTTGACCC\n")
    fp = {k: fingerprint_fasta(tmp_path / f"{k}.fa") for k in "abcd"}
    assert fp["a"]["sequence_sha256"] == fp["b"]["sequence_sha256"] != fp["c"]["sequence_sha256"]
    assert fp["a"]["sequence_sha256_normalized"] == fp["c"]["sequence_sha256_normalized"] != fp["d"]["sequence_sha256_normalized"]
    recs = []
    for k, repo in zip("abcd", ["NCBI_Virus", "Pathoplexus", "BV-BRC", "NCBI_Virus"]):
        r = StandardRecord(repository=repo, accession=k, data_type="genome", genome_length=15)
        r.sequence_sha256, r.sequence_sha256_normalized = fp[k]["sequence_sha256"], fp[k]["sequence_sha256_normalized"]
        recs.append(r)
    group_duplicates(recs, ["NCBI_Virus", "Pathoplexus", "BV-BRC"])
    assert len(recs) == 4                                                           # nothing removed
    assert len({r.duplicate_group_id for r in recs[:3]}) == 1 and recs[3].duplicate_group_id == ""
    assert [r.preferred for r in recs[:3]] == [True, False, False]                  # priority decides, configurable
    group_duplicates(recs, ["BV-BRC", "NCBI_Virus"])
    assert [r.preferred for r in recs[:3]] == [False, False, True]


def test_canonical_is_strand_independent():
    assert canonical("AAC") == canonical("GTT") == canonical("aac")


def test_nextflow_merge_and_shard_roundtrip(tmp_path):
    import subprocess, sys, csv
    script = Path(__file__).resolve().parents[1] / "nextflow" / "merge_dedup.py"
    def table(name, recs):
        p = tmp_path / name
        with open(p, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=StandardRecord.column_names(), delimiter="\t"); w.writeheader()
            for r in recs: w.writerow(r.to_row())
        return p
    a = table("a.tsv", [StandardRecord(repository="NCBI_Virus", accession="MN1.1", genbank_accession="MN1.1", data_type="genome", genome_length=10),
                        StandardRecord(repository="NCBI_Virus", accession="MN2.1", genbank_accession="MN2.1", data_type="genome", genome_length=11)])
    b = table("b.tsv", [StandardRecord(repository="Pathoplexus", accession="PP_1.1", genbank_accession="MN1", data_type="genome", genome_length=10)])
    subprocess.run([sys.executable, str(script), str(a), str(b), "--out-prefix", str(tmp_path)], check=True)
    merged = list(csv.DictReader(open(tmp_path / "merged_metadata.tsv"), delimiter="\t"))
    assert len(merged) == 3                                   # nothing dropped
    assert sum(1 for r in merged if r["duplicate_group_id"]) == 2
    subprocess.run([sys.executable, str(script), "--shard", str(tmp_path / "merged_metadata.tsv"), "--n", "2"], check=True, cwd=tmp_path)
    shard_lines = sum(len((tmp_path / f"shard_{i}.txt").read_text().splitlines()) for i in range(2))
    assert shard_lines == 2                                   # one preferred representative per group + the unique record


def test_secrets_are_redacted_from_urls_in_logs_and_reports():
    from modules.logger_setup import redact_secrets
    msg = "403 for url: https://eutils.ncbi.nlm.nih.gov/x?db=sra&api_key=ABC123secret&term=a"
    out = redact_secrets(msg)
    assert "ABC123secret" not in out and "api_key=***" in out and "term=a" in out


PATHOGENS = {"Acinetobacter baumannii": 470, "Klebsiella pneumoniae": 573, "Escherichia coli": 562,
             "Measles morbillivirus": 11234, "Severe acute respiratory syndrome coronavirus 2": 2697049,
             "Influenza A virus": 11320}


@pytest.mark.parametrize("name,taxid", PATHOGENS.items())
@pytest.mark.parametrize("scope", [{}, {"continents": ["Africa"]}, {"countries": ["Ethiopia"]}, {"regions": ["Eastern Africa"]}])
def test_same_config_serves_every_pathogen_and_geographic_scope(name, taxid, scope):
    """One config shape for all pathogens/scopes, for genomes and raw reads alike; no pathogen or region is special-cased."""
    cfg = {"organism": {"names": [name], "taxids": [taxid]}, "geography": dict(scope), "data_types": ["genome", "raw_reads"]}
    q = SearchQuery.from_config(cfg)
    assert q.names == [name] and q.taxids == [taxid]
    if not scope:
        assert q.countries is None                           # global = no restriction
    else:
        assert q.countries and all(isinstance(c, str) for c in q.countries)
        if "countries" in scope: assert q.countries == ["Ethiopia"]
        if "continents" in scope: assert "Kenya" in q.countries and "France" not in q.countries
    legacy = ReadsAdapter()
    legacy.configure({}, Path("x"))
    lc = legacy.legacy_config(q)
    assert lc["organism"]["taxids"] == [taxid]
    assert (lc["geography"]["countries"] == list(q.countries or []))
    assert get_adapter("ncbi_datasets").explain(q)["organism"] == "remote"


def test_europe_and_asian_country_selection():
    eu = resolve_geography_selection({"continents": ["Europe"]}); asia = resolve_geography_selection({"countries": ["Japan", "India"]})
    assert {"France", "Germany"} <= set(eu) and "Kenya" not in eu and sorted(asia) == ["India", "Japan"]


# ---------------------------------------------------------------- NCBI Virus timeout fallback / repository status
def _virus_report(acc, country, date="2022-03-01"):
    return {"accession": acc, "completeness": "COMPLETE", "length": 29000, "release_date": "2022-04-01T00:00:00Z",
            "virus": {"organism_name": "SARS-CoV-2", "tax_id": 2697049}, "isolate": {"name": acc, "collection_date": date},
            "location": {"geographic_location": country}}


class _TimeoutThenOk:
    """Heavy-filter requests fail with HTTP 500 (the API's query time limit); the unfiltered query works."""
    def __init__(self):
        self.calls = []
    def request(self, method, url, retries=None, params=None, **kw):
        import requests
        self.calls.append(dict(params or {}))
        if set(params or {}) & {"filter.geo_location", "filter.complete_only", "filter.host"}:
            resp = requests.Response(); resp.status_code = 500
            raise requests.HTTPError("HTTP 500", response=resp)
        class R:
            def json(_):
                return {"reports": [_virus_report("MW1.1", "Japan"), _virus_report("MW2.1", "France"),
                                    _virus_report("MW3.1", "India", date="2019-01-01")]}
        return R()


def test_ncbi_virus_server_timeout_falls_back_and_filters_locally():
    from modules.adapters.ncbi_virus import NcbiVirusAdapter
    ad = NcbiVirusAdapter(); ad.http = _TimeoutThenOk()
    ad.viral_taxa = lambda q: ["2697049"]
    q = SearchQuery.from_config({"organism": {"taxids": [2697049]}, "geography": {"countries": ["Japan", "India"]},
                                 "data_types": ["genome"], "dates": {"collection_date": {"start": "2022-01", "end": "2022-12"}}})
    got = [r.accession for r in ad.search(q)]
    assert got == ["MW1.1"]                       # France (wrong country) and India 2019 (wrong date) removed locally
    assert ad.notes and "fell back" in ad.notes[0]
    assert not (set(ad.http.calls[-1]) & {"filter.geo_location", "filter.complete_only"})


def test_workflow_reports_failed_empty_and_fallback_repositories(monkeypatch, tmp_path):
    from modules.adapters import workflow, registry
    from modules.adapters.base import RepositoryAdapter

    def make(name, behaviour, notes=()):
        class A(RepositoryAdapter):
            supported_data_types = ("genome",)
            capabilities = {}
            def search(self, query):
                self.notes.extend(notes)
                yield from behaviour()
            def download(self, record, dest_dir): return record
        A.name = name
        return A

    def ok():
        yield StandardRecord(repository="good", accession="A1", data_type="genome", genome_length=5)
    def empty():
        return iter(())
    def boom():
        yield StandardRecord(repository="partial", accession="P1", data_type="genome", genome_length=5)
        raise RuntimeError("HTTP 500 for https://x/y?api_key=SECRET")
    def dead():
        raise ConnectionError("down")
        yield
    monkeypatch.setattr(registry, "ADAPTERS", {"good": make("good", ok), "empty": make("empty", empty),
                        "partial": make("partial", boom), "dead": make("dead", dead), "slow": make("slow", ok, ["fell back"])})
    monkeypatch.setattr(workflow, "ADAPTERS", registry.ADAPTERS)
    monkeypatch.setattr(workflow, "get_adapter", lambda n, o, e: registry.ADAPTERS[n](o, e))
    cfg = {"organism": {"taxids": [1]}, "data_types": ["genome"], "repositories": ["all"], "output": {"base_dir": str(tmp_path)}}
    assert workflow.run(cfg, metadata_only=True) == 0              # repositories failed, others delivered
    import json
    summary = json.loads(next(tmp_path.glob("reports/retrieval_summary.json")).read_text())
    st = summary["repository_status"]
    assert st["good"]["status"] == "succeeded" and st["empty"]["status"] == "no_records"
    assert st["dead"]["status"] == "failed" and st["partial"]["status"] == "failed_partial" and st["partial"]["records"] == 1
    assert st["slow"]["status"] == "succeeded_with_fallback"
    assert "SECRET" not in json.dumps(summary)
    assert workflow.run(dict(cfg, strict=True), metadata_only=True) == 1


# ---- multi-country searches are split into country groups -----------------------------------------------------------
class _ChunkClient:
    def __init__(self, fail_on=()):
        self.calls, self.fail_on = [], set(fail_on)

    def resolve_taxids(self, names):
        return {n: 470 for n in names}

    def search(self, cfg, taxids, database=None, search_id=""):
        countries = tuple(cfg["geography"]["countries"])
        self.calls.append(countries)
        if self.fail_on & set(countries):
            raise ConnectionError("reset by peer")
        # every country returns its own run, and "Congo" also appears in the next group (wildcard overlap)
        return [_row(f"ERR_{c}", sample_origin_country=c) for c in countries] + [_row("ERR_SHARED", sample_origin_country=countries[0])]


def _chunk_query(countries, **kw):
    from modules.adapters.base import SearchQuery
    return SearchQuery(names=["Acinetobacter baumannii"], countries=countries, data_types=["raw_reads"], **kw)


def _chunk_adapter(client, size=3, prefilter="true"):
    ad = ReadsAdapter(client=client)
    ad.configure({"search": {"country_chunk_size": size, "ena_country_prefilter": prefilter}}, Path("/tmp/_chunk_out"))
    ad._db = lambda: None
    ad._filter = lambda rows, legacy: rows          # the geography/date re-check has its own tests
    return ad


def test_exhaustive_multi_country_search_is_split_merged_and_deduplicated():
    client = _ChunkClient()
    countries = ["Kenya", "Ethiopia", "Uganda", "Ghana", "Nigeria", "Egypt", "Mali"]
    recs = list(_chunk_adapter(client).search(_chunk_query(countries)))
    assert client.calls == [("Kenya", "Ethiopia", "Uganda"), ("Ghana", "Nigeria", "Egypt"), ("Mali",)]
    accs = sorted(r.accession for r in recs)
    assert accs == sorted([f"ERR_{c}" for c in countries] + ["ERR_SHARED"])       # shared run kept once


def test_small_or_bounded_searches_are_not_split():
    client = _ChunkClient()
    list(_chunk_adapter(client, size=3).search(_chunk_query(["Kenya", "Ethiopia", "Uganda"])))
    assert len(client.calls) == 1
    client2 = _ChunkClient()
    list(_chunk_adapter(client2, size=2).search(_chunk_query(["Kenya", "Ethiopia", "Uganda", "Ghana"], max_results=5)))
    assert len(client2.calls) == 1


def test_failed_group_is_reported_not_skipped_and_other_groups_are_kept():
    client = _ChunkClient(fail_on={"Ghana"})
    ad = _chunk_adapter(client)
    got = []
    with pytest.raises(RuntimeError, match=r"1 country group\(s\) could not be retrieved \(Ghana, Nigeria, Egypt\)"):
        for r in ad.search(_chunk_query(["Kenya", "Ethiopia", "Uganda", "Ghana", "Nigeria", "Egypt", "Mali"])):
            got.append(r.accession)
    assert {"ERR_Kenya", "ERR_Ethiopia", "ERR_Uganda", "ERR_Mali"} <= set(got) and "ERR_Malihana" not in got
    assert any("INCOMPLETE" in n for n in ad.notes)


def test_no_splitting_when_the_country_prefilter_is_off():
    client = _ChunkClient()
    list(_chunk_adapter(client, size=2, prefilter="false").search(_chunk_query(["Kenya", "Ethiopia", "Uganda", "Ghana"])))
    assert len(client.calls) == 1      # a global query repeated per group would only multiply the work

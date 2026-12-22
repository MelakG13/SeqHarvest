import pytest
import requests

from pipeline.modules.database import RunDatabase
from pipeline.modules.discovery import EUTILS_URL, ENA_URL, SequenceRepositoryClient


class _Response:
    def __init__(self, text="", content=None, status_code=200, headers=None):
        self.text = text
        self.content = content if content is not None else text.encode("utf-8")
        self.status_code = status_code
        self.headers = headers or {}

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"HTTP {self.status_code}", response=self)


def test_biosample_first_discovery_stages_tables_and_resumes_across_stages(
    monkeypatch, tmp_path
):
    database = RunDatabase(tmp_path / "runs.sqlite")
    monkeypatch.setattr("pipeline.modules.discovery.time.sleep", lambda *_a: None)

    biosample_xml = """<BioSampleSet>
      <BioSample id="101" accession="SAMN101" submission_date="2023-01-10" last_update="2023-02-15">
        <Ids><Id db="BioSample">SAMN101</Id></Ids>
        <Description><Organism taxonomy_id="470"><OrganismName>Acinetobacter baumannii</OrganismName></Organism></Description>
        <Attributes>
          <Attribute harmonized_name="geo_loc_name">Ethiopia: Addis Ababa</Attribute>
          <Attribute harmonized_name="collection_date">2022-11</Attribute>
        </Attributes>
      </BioSample>
      <BioSample id="102" accession="SAMN102" submission_date="2023-01-11">
        <Ids><Id db="BioSample">SAMN102</Id></Ids>
        <Description><Organism taxonomy_id="470"><OrganismName>Acinetobacter baumannii</OrganismName></Organism></Description>
        <Attributes>
          <Attribute harmonized_name="geo_loc_name">Germany: Berlin</Attribute>
        </Attributes>
      </BioSample>
    </BioSampleSet>"""

    elink_xml = """<eLinkResult>
      <LinkSet>
        <IdList><Id>101</Id></IdList>
        <LinkSetDb><Link><Id>9001</Id></Link></LinkSetDb>
      </LinkSet>
    </eLinkResult>"""

    runinfo_csv = (
        "Run,Experiment,BioSample,BioProject,TaxID,ScientificName,Platform,Model,"
        "LibraryStrategy,LibrarySource,LibrarySelection,LibraryLayout,spots,bases,"
        "avgLength,ReleaseDate\n"
        "SRR9001,SRX9001,SAMN101,PRJNA1,470,Acinetobacter baumannii,"
        "ILLUMINA,MiSeq,WGS,GENOMIC,RANDOM,PAIRED,100,25000,250,2023-03-01\n"
    )

    sra_xml = """<EXPERIMENT_PACKAGE_SET><EXPERIMENT_PACKAGE>
      <EXPERIMENT accession="SRX9001"><DESIGN><LIBRARY_DESCRIPTOR>
        <LIBRARY_STRATEGY>WGS</LIBRARY_STRATEGY><LIBRARY_LAYOUT><PAIRED/></LIBRARY_LAYOUT>
      </LIBRARY_DESCRIPTOR></DESIGN><PLATFORM><ILLUMINA><INSTRUMENT_MODEL>MiSeq</INSTRUMENT_MODEL></ILLUMINA></PLATFORM></EXPERIMENT>
      <SAMPLE accession="SRS1"><IDENTIFIERS><EXTERNAL_ID namespace="BioSample">SAMN101</EXTERNAL_ID></IDENTIFIERS>
        <SAMPLE_NAME><TAXON_ID>470</TAXON_ID><SCIENTIFIC_NAME>Acinetobacter baumannii</SCIENTIFIC_NAME></SAMPLE_NAME>
        <SAMPLE_ATTRIBUTES><SAMPLE_ATTRIBUTE><TAG>geographic location (country and/or sea)</TAG><VALUE>Ethiopia: Addis Ababa</VALUE></SAMPLE_ATTRIBUTE></SAMPLE_ATTRIBUTES>
      </SAMPLE>
      <RUN_SET><RUN accession="SRR9001" total_spots="100" total_bases="25000"/></RUN_SET>
    </EXPERIMENT_PACKAGE></EXPERIMENT_PACKAGE_SET>"""

    # First run fails during elink after staging BioSamples in ncbi_biosamples.
    def failing_get(url, params):
        if url.endswith("esearch.fcgi"):
            assert params["db"] == "biosample"
            return _Response(
                "<eSearchResult><Count>2</Count><WebEnv>bs-env</WebEnv><QueryKey>1</QueryKey></eSearchResult>"
            )
        if url.endswith("efetch.fcgi") and params.get("db") == "biosample":
            return _Response(biosample_xml)
        if url.endswith("elink.fcgi"):
            raise RuntimeError("simulated interruption during elink")
        raise AssertionError(f"Unexpected request before resume: {url} {params}")

    client = SequenceRepositoryClient()
    client._get = failing_get
    config = {
        "organism": {},
        "geography": {"countries": ["Ethiopia"]},
        "search": {
            "sources": ["NCBI"],
            "library_strategy": "WGS",
            "ncbi_discovery_route": "biosample_first",
            "max_results": None,
        },
    }

    with pytest.raises(RuntimeError, match="during elink"):
        client.search(config, [470], database=database, search_id="bs-stage-test")

    state = database.get_discovery_search("bs-stage-test")
    assert state["status"] == "INTERRUPTED"
    attempt_id = state["providers"]["NCBI"]["active_attempt_id"]
    assert state["providers"]["NCBI"]["cursor"]["stage"] == "biosample_linking"
    # Both organism-matched BioSamples are staged before sample-origin filtering.
    staged_bs = database.get_ncbi_biosamples(attempt_id)
    assert [b["biosample_uid"] for b in staged_bs] == ["101", "102"]

    # Resume must pick up from biosample_linking without re-running BioSample ESearch/EFetch.
    resumed_calls = []

    def resumed_get(url, params):
        resumed_calls.append((url, dict(params)))
        if url.endswith("esearch.fcgi") or (
            url.endswith("efetch.fcgi") and params.get("db") == "biosample"
        ):
            raise AssertionError("BioSample search stage already committed")
        if url.endswith("elink.fcgi"):
            return _Response(elink_xml)
        if url.endswith("efetch.fcgi") and params.get("rettype") == "runinfo":
            return _Response(runinfo_csv)
        return _Response(sra_xml)

    resumed_client = SequenceRepositoryClient()
    resumed_client._get = resumed_get
    records = resumed_client.search(
        config, [470], database=database, search_id="bs-stage-test", resume=True
    )

    assert len(records) == 1
    assert records[0]["run_accession"] == "SRR9001"
    assert records[0]["geo_loc_name"] == "Ethiopia: Addis Ababa"
    assert records[0]["submission_date"] == "2023-01-10"
    assert database.get_discovery_search("bs-stage-test")["status"] == "COMPLETE"
    assert [u["sra_uid"] for u in database.get_ncbi_sra_uids(attempt_id)] == ["9001"]
    links = database.get_ncbi_biosample_run_links(attempt_id)
    assert links[0]["run_accession"] == "SRR9001"


def test_ncbi_enrichment_parses_mixs_geo_and_ena_updates_and_http400_split(monkeypatch):
    client = SequenceRepositoryClient()
    xml = """<EXPERIMENT_PACKAGE_SET><EXPERIMENT_PACKAGE>
      <SAMPLE accession="SRS1"><IDENTIFIERS><EXTERNAL_ID namespace="BioSample">SAMN9</EXTERNAL_ID></IDENTIFIERS>
        <SAMPLE_NAME><TAXON_ID>562</TAXON_ID><SCIENTIFIC_NAME>Escherichia coli</SCIENTIFIC_NAME></SAMPLE_NAME>
        <SAMPLE_ATTRIBUTES>
          <SAMPLE_ATTRIBUTE><TAG>geographic location (country and/or sea)</TAG><VALUE>Kenya: Nairobi</VALUE></SAMPLE_ATTRIBUTE>
          <SAMPLE_ATTRIBUTE><TAG>host disease</TAG><VALUE>Sepsis</VALUE></SAMPLE_ATTRIBUTE>
          <SAMPLE_ATTRIBUTE><TAG>lat lon</TAG><VALUE>1.29 S 36.82 E</VALUE></SAMPLE_ATTRIBUTE>
        </SAMPLE_ATTRIBUTES>
      </SAMPLE>
      <RUN_SET><RUN accession="SRR9" total_spots="50" total_bases="5000"/></RUN_SET>
    </EXPERIMENT_PACKAGE></EXPERIMENT_PACKAGE_SET>"""
    monkeypatch.setattr(client, "_get", lambda *_a, **_kw: _Response(xml))

    enriched = client.enrich_ncbi_records([{"run_accession": "SRR9"}])
    assert enriched[0]["geo_loc_name"] == "Kenya: Nairobi"
    assert enriched[0]["collection_country"] == "Kenya: Nairobi"
    assert enriched[0]["host_disease"] == "Sepsis"
    assert enriched[0]["lat_lon"] == "1.29 S 36.82 E"

    # ENA standardization captures last_updated & collection_date_start/end.
    ena_std = SequenceRepositoryClient._standardize_ena(
        {
            "run_accession": "ERR5",
            "collection_date": "",
            "collection_date_start": "2021-01-01",
            "collection_date_end": "2021-03-01",
            "last_updated": "2024-04-01",
            "instrument_platform": "ILLUMINA",
        }
    )
    assert ena_std["collection_date"] == "2021-01-01/2021-03-01"
    assert ena_std["last_update_date"] == "2024-04-01"

    # ENA lookup splits on HTTP 400 and preserves valid accessions.
    batches = []

    def fake_ena_get(_url, params):
        q = params["query"]
        batches.append(q)
        if '"BAD"' in q:
            raise requests.HTTPError("400", response=_Response(status_code=400))
        return _Response("sample_accession\tscientific_name\nSAME1\tEscherichia coli\n")

    client._get = fake_ena_get
    rows = client._ena_lookup("sample", "sample_accession", ["SAME1", "BAD"], "sample_accession,scientific_name")
    assert len(rows) == 1
    assert rows[0]["sample_accession"] == "SAME1"
    assert len(batches) == 3


def test_ncbi_sra_query_builder_includes_optional_clauses():
    base = SequenceRepositoryClient._build_ncbi_sra_query([562], False, "WGS", None)
    assert base == 'txid562[Organism:exp] AND "WGS"[Strategy]'

    full = SequenceRepositoryClient._build_ncbi_sra_query(
        [562],
        False,
        "WGS",
        {
            "search": {
                "library_layout": "PAIRED",
                "library_source": "GENOMIC",
                "library_selection": "RANDOM",
                "instrument_platforms": ["ILLUMINA"],
            }
        },
    )
    assert '"PAIRED"[Layout]' in full
    assert '"GENOMIC"[Source]' in full
    assert '"RANDOM"[Selection]' in full
    assert '"ILLUMINA"[Platform]' in full


def _run_two_biosample_sra_fixture(tmp_path, monkeypatch, runinfo_rows):
    """Run a two-BioSample discovery with controlled SRA RunInfo responses."""
    database = RunDatabase(tmp_path / "runs.sqlite")
    monkeypatch.setattr("pipeline.modules.discovery.time.sleep", lambda *_a: None)

    biosample_xml = """<BioSampleSet>
      <BioSample id="201" accession="SAMN201">
        <Description><Organism taxonomy_id="470">
          <OrganismName>Acinetobacter baumannii</OrganismName>
        </Organism></Description>
        <Attributes>
          <Attribute harmonized_name="geo_loc_name">Ethiopia</Attribute>
        </Attributes>
      </BioSample>
      <BioSample id="202" accession="SAMN202">
        <Description><Organism taxonomy_id="470">
          <OrganismName>Acinetobacter baumannii</OrganismName>
        </Organism></Description>
        <Attributes>
          <Attribute harmonized_name="geo_loc_name">Ethiopia</Attribute>
        </Attributes>
      </BioSample>
    </BioSampleSet>"""

    elink_xml = """<eLinkResult>
      <LinkSet>
        <IdList><Id>201</Id></IdList>
        <LinkSetDb><Link><Id>9001</Id></Link></LinkSetDb>
      </LinkSet>
      <LinkSet>
        <IdList><Id>202</Id></IdList>
        <LinkSetDb><Link><Id>9002</Id></Link></LinkSetDb>
      </LinkSet>
    </eLinkResult>"""

    runinfo_csv = (
        "Run,Experiment,BioSample,BioProject,TaxID,ScientificName,Platform,Model,"
        "LibraryStrategy,LibrarySource,LibrarySelection,LibraryLayout,spots,bases,"
        "avgLength,ReleaseDate\n"
        + "".join(row + "\n" for row in runinfo_rows)
    )

    sra_xml = """<EXPERIMENT_PACKAGE_SET><EXPERIMENT_PACKAGE>
      <EXPERIMENT accession="SRX201"><DESIGN><LIBRARY_DESCRIPTOR>
        <LIBRARY_STRATEGY>WGS</LIBRARY_STRATEGY>
        <LIBRARY_LAYOUT><PAIRED/></LIBRARY_LAYOUT>
      </LIBRARY_DESCRIPTOR></DESIGN>
      <PLATFORM><ILLUMINA><INSTRUMENT_MODEL>MiSeq</INSTRUMENT_MODEL></ILLUMINA></PLATFORM>
      </EXPERIMENT>
      <SAMPLE accession="SRS201">
        <IDENTIFIERS><EXTERNAL_ID namespace="BioSample">SAMN201</EXTERNAL_ID></IDENTIFIERS>
        <SAMPLE_NAME><TAXON_ID>470</TAXON_ID>
          <SCIENTIFIC_NAME>Acinetobacter baumannii</SCIENTIFIC_NAME>
        </SAMPLE_NAME>
      </SAMPLE>
      <RUN_SET><RUN accession="SRR201" total_spots="100" total_bases="25000"/></RUN_SET>
    </EXPERIMENT_PACKAGE></EXPERIMENT_PACKAGE_SET>"""

    def fake_get(url, params):
        if url.endswith("esearch.fcgi"):
            return _Response(
                "<eSearchResult><Count>2</Count><WebEnv>two-bs-env</WebEnv>"
                "<QueryKey>1</QueryKey></eSearchResult>"
            )
        if url.endswith("efetch.fcgi") and params.get("db") == "biosample":
            return _Response(biosample_xml)
        if url.endswith("elink.fcgi"):
            return _Response(elink_xml)
        if url.endswith("efetch.fcgi") and params.get("rettype") == "runinfo":
            return _Response(runinfo_csv)
        if url.endswith("efetch.fcgi") and params.get("db") == "sra":
            return _Response(sra_xml)
        raise AssertionError(f"Unexpected request: {url} {params}")

    client = SequenceRepositoryClient()
    client._get = fake_get
    config = {
        "organism": {},
        "geography": {},
        "search": {
            "sources": ["NCBI"],
            "library_strategy": "WGS",
            "ncbi_discovery_route": "biosample_first",
            "max_results": None,
        },
    }

    records = client.search(
        config, [470], database=database, search_id="two-biosample-test"
    )
    state = database.get_discovery_search("two-biosample-test")
    attempt_id = state["providers"]["NCBI"]["active_attempt_id"]
    return records, database, attempt_id


def test_biosample_first_does_not_assign_one_run_to_an_unrelated_biosample(
    monkeypatch, tmp_path
):
    records, database, attempt_id = _run_two_biosample_sra_fixture(
        tmp_path,
        monkeypatch,
        [
            "SRR201,SRX201,SAMN201,PRJNA201,470,Acinetobacter baumannii,"
            "ILLUMINA,MiSeq,WGS,GENOMIC,RANDOM,PAIRED,100,25000,250,2023-03-01",
            "SRR202,SRX202,SAMN202,PRJNA202,470,Acinetobacter baumannii,"
            "ILLUMINA,MiSeq,AMPLICON,GENOMIC,PCR,PAIRED,100,25000,250,2023-03-01",
        ],
    )

    links = {
        item["biosample_uid"]: item["run_accession"]
        for item in database.get_ncbi_biosample_run_links(attempt_id)
    }
    uid_statuses = {
        item["sra_uid"]: item["status"]
        for item in database.get_ncbi_sra_uids(attempt_id)
    }

    assert [record["run_accession"] for record in records] == ["SRR201"]
    assert links == {"201": "SRR201", "202": ""}
    assert uid_statuses == {
        "9001": "FETCHED",
        "9002": "FETCHED_NO_MATCHING_RUNS",
    }


def test_biosample_first_checkpoints_uids_when_no_wgs_runs_match(
    monkeypatch, tmp_path
):
    records, database, attempt_id = _run_two_biosample_sra_fixture(
        tmp_path,
        monkeypatch,
        [
            "SRR201,SRX201,SAMN201,PRJNA201,470,Acinetobacter baumannii,"
            "ILLUMINA,MiSeq,AMPLICON,GENOMIC,PCR,PAIRED,100,25000,250,2023-03-01",
            "SRR202,SRX202,SAMN202,PRJNA202,470,Acinetobacter baumannii,"
            "ILLUMINA,MiSeq,RNA-Seq,TRANSCRIPTOMIC,RANDOM,PAIRED,100,25000,250,2023-03-01",
        ],
    )

    links = database.get_ncbi_biosample_run_links(attempt_id)
    uid_statuses = {
        item["sra_uid"]: item["status"]
        for item in database.get_ncbi_sra_uids(attempt_id)
    }

    assert records == []
    assert all(not item["run_accession"] for item in links)
    assert uid_statuses == {
        "9001": "FETCHED_NO_MATCHING_RUNS",
        "9002": "FETCHED_NO_MATCHING_RUNS",
    }

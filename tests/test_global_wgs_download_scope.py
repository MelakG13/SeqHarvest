import pytest
import requests

from pipeline.modules.discovery import SequenceRepositoryClient
from pipeline.pipeline import filter_records


def test_platform_layout_and_strategy_filters_apply_independently():
    records = [
        {
            "run_accession": "SRR1",
            "country": "Kenya",
            "library_strategy": "WGS",
            "library_layout": "PAIRED",
            "sequencing_platform": "ILLUMINA",
            "instrument_model": "Illumina NovaSeq 6000",
            "fastq_ftp": "ftp.sra.ebi.ac.uk/a.fastq.gz",
        },
        {
            "run_accession": "SRR2",
            "country": "Kenya",
            "library_strategy": "AMPLICON",
            "library_layout": "SINGLE",
            "sequencing_platform": "ILLUMINA",
            "instrument_model": "MiSeq",
        },
        {
            "run_accession": "SRR3",
            "country": "Kenya",
            "library_strategy": "WGS",
            "library_layout": "SINGLE",
            "sequencing_platform": "OXFORD_NANOPORE",
            "instrument_model": "MinION",
        },
    ]
    config = {
        "geography": {"continent": "Africa", "countries": ["Kenya"]},
        "search": {
            "library_strategy": "WGS",
            "library_layout": "PAIRED",
            "platforms": ["Illumina"],
        },
    }

    result = filter_records(records, config)

    assert [record["run_accession"] for record in result] == ["SRR1"]
    assert result[0]["continent"] == "Africa"


def test_sequencing_platform_model_and_library_filters_are_independent():
    record = {
        "run_accession": "SRR1",
        "country": "Kenya",
        "library_strategy": "WGS",
        "library_source": "GENOMIC",
        "library_selection": "RANDOM",
        "library_layout": "PAIRED",
        "sequencing_platform": "ILLUMINA",
        "instrument_platform": "ILLUMINA",
        "instrument_model": "NovaSeq X Plus",
        "platform_family": "ILLUMINA",
        "sequencing_technology": "SHORT_READ",
    }

    filters = [
        {"platforms": ["Illumina"]},
        {"sequencing_technologies": ["short_read"]},
        {"instrument_platforms": ["illumina"]},
        {"instrument_models": ["NovaSeq X"]},
        {"library_strategies": ["wgs"]},
        {"library_source": "genomic"},
        {"library_selection": "random"},
    ]
    for selected_filter in filters:
        result = filter_records(
            [record],
            {"search": {"library_layout": "ANY", **selected_filter}},
        )
        assert [row["run_accession"] for row in result] == ["SRR1"]


def test_missing_platform_metadata_is_reported_not_mislabeled_as_other():
    record = {"run_accession": "SRR1", "country": "Kenya"}

    result = filter_records(
        [record],
        {"search": {"platforms": ["ILLUMINA"]}},
        include_excluded=True,
    )

    assert result[0] == []
    assert result[1][0]["search_exclusion_reason"] == "missing_platform_metadata"


def test_missing_fastq_is_excluded_only_when_requested():
    records = [
        {"run_accession": "SRR1", "country": "Germany", "library_strategy": "WGS"},
        {
            "run_accession": "SRR2",
            "country": "Germany",
            "library_strategy": "WGS",
            "fastq_ftp": "https://example.org/reads.fastq.gz",
        },
    ]
    config = {
        "search": {
            "library_strategy": "WGS",
            "exclude_missing_fastq": True,
        }
    }

    result = filter_records(records, config)

    assert [record["run_accession"] for record in result] == ["SRR2"]


def test_zero_read_filter_does_not_exclude_unknown_read_counts():
    records = [
        {"run_accession": "SRR1", "country": "Germany", "library_strategy": "WGS"},
        {
            "run_accession": "SRR2",
            "country": "Germany",
            "library_strategy": "WGS",
            "read_count": "0",
        },
    ]

    result = filter_records(
        records,
        {"search": {"library_strategy": "WGS"}, "filters": {"exclude_zero_reads": True}},
    )

    assert [record["run_accession"] for record in result] == ["SRR1"]


def test_max_results_records_are_explicitly_reported_as_excluded():
    records = [
        {"run_accession": "SRR1", "country": "Kenya", "library_strategy": "WGS"},
        {"run_accession": "SRR2", "country": "Kenya", "library_strategy": "WGS"},
    ]

    matches, excluded = filter_records(
        records,
        {
            "search": {"library_strategy": "WGS", "max_results": 1},
            "geography": {},
        },
        include_excluded=True,
    )

    assert [row["run_accession"] for row in matches] == ["SRR1"]
    assert excluded[0]["run_accession"] == "SRR2"
    assert excluded[0]["search_exclusion_reason"] == "exceeds_configured_max_results"


def test_year_only_collection_dates_are_compared_as_an_interval():
    records = [
        {
            "run_accession": "SRR1",
            "country": "Kenya",
            "library_strategy": "WGS",
            "collection_date": "2019",
        }
    ]

    result = filter_records(
        records,
        {
            "search": {"library_strategy": "WGS"},
            "filters": {
                "collection_date_from": "2019-06-01",
                "collection_date_to": "2019-06-30",
            },
        },
    )

    assert [record["run_accession"] for record in result] == ["SRR1"]


def test_reconcile_sources_by_run_accession_and_keep_ena_fastq_links():
    client = SequenceRepositoryClient(email="test@example.org")
    client.search_ena = lambda *args: [
        {
            "run_accession": "ERR1",
            "fastq_ftp": "ftp.sra.ebi.ac.uk/reads.fastq.gz",
            "source_database": "ENA",
        }
    ]
    client.search_ncbi = lambda *args: [
        {
            "run_accession": "ERR1",
            "biosample_accession": "SAME1",
            "source_database": "NCBI",
        },
        {"run_accession": "SRR2", "source_database": "NCBI"},
    ]

    result = client.search(
        {
            "organism": {"all_organisms": False},
            "search": {"sources": ["ENA", "NCBI"]},
        },
        [562],
    )

    assert len(result) == 2
    merged = next(record for record in result if record["run_accession"] == "ERR1")
    assert merged["source_database"] == "BOTH"
    assert merged["biosample_accession"] == "SAME1"
    assert merged["fastq_ftp"].endswith("reads.fastq.gz")


def test_ena_metadata_standardization_preserves_fields_and_classifies_platform():
    record = SequenceRepositoryClient._standardize_ena(
        {
            "run_accession": "ERR1",
            "instrument_platform": "",
            "instrument_model": "Illumina NovaSeq X Plus",
            "library_layout": "PAIRED",
            "read_count": "10",
            "base_count": "2500",
            "fastq_ftp": "https://example.org/R1.fastq.gz",
            "host": "Homo sapiens",
        }
    )

    assert record["platform_family"] == "ILLUMINA"
    assert record["sequencing_technology"] == "SHORT_READ"
    assert record["avg_read_length"] == "125.0"
    assert record["avg_length_per_spot"] == "250.0"
    assert record["host"] == "Homo sapiens"


@pytest.mark.parametrize(
    ("platform", "model", "family", "technology"),
    [
        ("OXFORD_NANOPORE", "MinION", "OXFORD_NANOPORE", "LONG_READ"),
        ("PACBIO_SMRT", "Sequel II", "PACBIO_SMRT", "LONG_READ"),
        ("ION_TORRENT", "Ion Torrent S5", "ION_TORRENT", "SHORT_READ"),
        ("BGI", "DNBSEQ-T7", "BGI_MGI", "SHORT_READ"),
        ("UNKNOWN_VENDOR", "Unknown instrument", "OTHER", "UNKNOWN"),
    ],
)
def test_classifies_platform_family_separately_from_instrument_model(
    platform, model, family, technology
):
    record = SequenceRepositoryClient._standardize_ena(
        {"instrument_platform": platform, "instrument_model": model}
    )

    assert record["platform_family"] == family
    assert record["sequencing_technology"] == technology
    assert record["instrument_model"] == model


def test_unknown_platform_values_are_reported_as_missing_metadata():
    record = SequenceRepositoryClient._standardize_ena(
        {"instrument_platform": "UNKNOWN", "instrument_model": "not provided"}
    )

    assert record["platform_family"] == "UNKNOWN"
    assert record["platform_metadata_status"] == "MISSING"


def test_ena_discovery_pages_and_enriches_sample_and_study_metadata():
    class Response:
        def __init__(self, text):
            self.text = text

        def raise_for_status(self):
            return None

    client = SequenceRepositoryClient()
    client.ena_page_size = 2
    requested_limits = []

    def fake_get(_url, params, **_kwargs):
        if params["result"] == "read_run":
            requested_limits.append(int(params["limit"]))
            rows = [
                ["ERR1", "SAME1", "PRJ1", "WGS", "PAIRED", "ILLUMINA", "https://e.org/1.gz"],
                ["ERR2", "SAME2", "PRJ2", "WGS", "SINGLE", "OXFORD_NANOPORE", ""],
                ["ERR3", "SAME3", "PRJ3", "WGS", "PAIRED", "PACBIO_SMRT", ""],
            ]
            body = (
                "run_accession\tsample_accession\tstudy_accession\tlibrary_strategy\t"
                "library_layout\tinstrument_platform\tfastq_ftp\n"
                + "".join("\t".join(row) + "\n" for row in rows)
            )
            return Response(body)
        if params["result"] == "sample":
            return Response(
                "sample_accession\tsecondary_sample_accession\ttax_id\tscientific_name\t"
                "strain\tcountry\tcollection_date\n"
                "SAME1\t\t562\tEscherichia coli\tK12\tKenya\t2020\n"
                "SAME2\t\t562\tEscherichia coli\tB\tUganda\t2021\n"
                "SAME3\t\t562\tEscherichia coli\tC\tTanzania\t2022\n"
            )
        return Response(
            "study_accession\tsecondary_study_accession\tstudy_title\tstudy_description\tfirst_public\n"
            "PRJ1\t\tProject 1\tDescription 1\t2020-01-01\n"
            "PRJ2\t\tProject 2\tDescription 2\t2021-01-01\n"
            "PRJ3\t\tProject 3\tDescription 3\t2022-01-01\n"
        )

    client._get = fake_get
    records = client.search_ena([562], False, "WGS", None)

    assert requested_limits == [0]
    assert len(records) == 3
    assert records[0]["strain"] == "K12"
    assert records[0]["collection_country"] == "Kenya"
    assert records[0]["study_title"] == "Project 1"
    assert records[0]["raw_ena_metadata"]["run_accession"] == "ERR1"
    assert records[0]["raw_ena_sample_metadata"]["sample_accession"] == "SAME1"


def test_ncbi_search_uses_public_runinfo_and_normalizes_run_identifiers(monkeypatch):
    class Response:
        def __init__(self, text):
            self.text = text
            self.content = text.encode()

        def raise_for_status(self):
            return None

    class Session:
        headers = {}

        def __init__(self):
            self.responses = [
                Response("<eSearchResult><Count>1</Count><WebEnv>env</WebEnv><QueryKey>1</QueryKey></eSearchResult>"),
                Response(
                    "Run,Experiment,BioSample,BioProject,TaxID,ScientificName,Platform,Model,"
                    "LibraryStrategy,LibrarySource,LibrarySelection,LibraryLayout,spots,bases,avgLength,ReleaseDate\n"
                    "SRR1,SRX1,SAMN1,PRJNA1,562,Escherichia coli,ILLUMINA,MiSeq,WGS,GENOMIC,RANDOM,PAIRED,10,2500,250,2024-01-01\n"
                ),
                Response(
                    """<EXPERIMENT_PACKAGE_SET><EXPERIMENT_PACKAGE>
                    <EXPERIMENT accession="SRX1"><TITLE>Experiment title</TITLE>
                    <DESIGN><LIBRARY_DESCRIPTOR><LIBRARY_STRATEGY>WGS</LIBRARY_STRATEGY>
                    <LIBRARY_SOURCE>GENOMIC</LIBRARY_SOURCE><LIBRARY_SELECTION>RANDOM</LIBRARY_SELECTION>
                    <LIBRARY_LAYOUT><PAIRED/></LIBRARY_LAYOUT></LIBRARY_DESCRIPTOR></DESIGN>
                    <PLATFORM><ILLUMINA><INSTRUMENT_MODEL>MiSeq</INSTRUMENT_MODEL></ILLUMINA></PLATFORM>
                    </EXPERIMENT>
                    <STUDY><IDENTIFIERS><EXTERNAL_ID namespace="BioProject">PRJNA1</EXTERNAL_ID></IDENTIFIERS>
                    <DESCRIPTOR><STUDY_TITLE>Project title</STUDY_TITLE></DESCRIPTOR>
                    <STUDY_LINKS><STUDY_LINK><XREF_LINK><DB>pubmed</DB><ID>12345</ID></XREF_LINK></STUDY_LINK></STUDY_LINKS></STUDY>
                    <SAMPLE accession="SRS1"><IDENTIFIERS><EXTERNAL_ID namespace="BioSample">SAMN1</EXTERNAL_ID></IDENTIFIERS>
                    <SAMPLE_NAME><TAXON_ID>562</TAXON_ID><SCIENTIFIC_NAME>Escherichia coli</SCIENTIFIC_NAME></SAMPLE_NAME>
                    <SAMPLE_ATTRIBUTES><SAMPLE_ATTRIBUTE><TAG>strain</TAG><VALUE>K12</VALUE></SAMPLE_ATTRIBUTE>
                    <SAMPLE_ATTRIBUTE><TAG>geo_loc_name</TAG><VALUE>Kenya</VALUE></SAMPLE_ATTRIBUTE></SAMPLE_ATTRIBUTES>
                    </SAMPLE>
                    <RUN_SET><RUN accession="SRR1" total_spots="10" total_bases="2500">
                    <SRAFiles><SRAFile semantic_name="fastq" filename="reads.fastq.gz" size="42" md5="abcd"/></SRAFiles>
                    </RUN></RUN_SET></EXPERIMENT_PACKAGE></EXPERIMENT_PACKAGE_SET>"""
                ),
            ]

        def get(self, *_args, **_kwargs):
            return self.responses.pop(0)

    monkeypatch.setattr("pipeline.modules.discovery.time.sleep", lambda _seconds: None)
    client = SequenceRepositoryClient(email="user@example.org", session=Session())

    rows = client.search_ncbi([562], False, "WGS", 1)

    assert rows[0]["run_accession"] == "SRR1"
    assert rows[0]["biosample_accession"] == "SAMN1"
    assert rows[0]["bioproject_accession"] == "PRJNA1"
    assert rows[0]["source_database"] == "NCBI"
    assert rows[0]["sequencing_technology"] == "SHORT_READ"
    assert rows[0]["strain"] == "K12"
    assert rows[0]["study_title"] == "Project title"
    assert rows[0]["pubmed_id"] == "12345"
    assert rows[0]["ncbi_fastq_files"][0]["filename"] == "reads.fastq.gz"


def test_ncbi_runinfo_results_are_paginated_and_enriched_in_batches(monkeypatch):
    class Response:
        def __init__(self, text):
            self.text = text
            self.content = text.encode()

        def raise_for_status(self):
            return None

    class Session:
        headers = {}

        def __init__(self):
            self.runinfo_offsets = []
            self.xml_batches = []

        def get(self, url, params, timeout):
            if "esearch.fcgi" in url:
                return Response(
                    "<eSearchResult><Count>3</Count><WebEnv>env</WebEnv>"
                    "<QueryKey>1</QueryKey></eSearchResult>"
                )
            if params.get("rettype") == "runinfo":
                offset = int(params["retstart"])
                self.runinfo_offsets.append(offset)
                lines = [
                    "Run,Experiment,BioSample,BioProject,TaxID,ScientificName,Platform,Model,"
                    "LibraryStrategy,LibrarySource,LibrarySelection,LibraryLayout,spots,bases,avgLength,ReleaseDate\n",
                    *[
                        f"SRR{index},SRX{index},SAMN{index},PRJNA1,562,Escherichia coli,"
                        "ILLUMINA,MiSeq,WGS,GENOMIC,RANDOM,PAIRED,10,2500,250,2024-01-01\n"
                        for index in range(offset + 1, min(offset + 3, 4))
                    ],
                ]
                return Response("".join(lines))
            accessions = params["id"].split(",")
            self.xml_batches.append(accessions)
            packages = "".join(
                f"""<EXPERIMENT_PACKAGE><EXPERIMENT accession="SRX{int(accession[3:])}"/>
                <SAMPLE accession="SRS{int(accession[3:])}"/>
                <RUN_SET><RUN accession="{accession}" total_spots="10" total_bases="2500"/></RUN_SET>
                </EXPERIMENT_PACKAGE>"""
                for accession in accessions
            )
            return Response(f"<EXPERIMENT_PACKAGE_SET>{packages}</EXPERIMENT_PACKAGE_SET>")

    session = Session()
    monkeypatch.setattr("pipeline.modules.discovery.time.sleep", lambda _seconds: None)
    client = SequenceRepositoryClient(
        email="user@example.org", session=session
    )
    client.ncbi_page_size = 2
    client.ncbi_enrichment_batch_size = 2
    rows = client.search_ncbi([562], False, "WGS", None)

    assert len(rows) == 3
    assert session.runinfo_offsets == [0, 2]
    assert session.xml_batches == [["SRR1", "SRR2"], ["SRR3"]]
    assert rows[-1]["read_count"] == "10"


def test_ncbi_malformed_enrichment_batch_is_split_without_dropping_runs(monkeypatch):
    class Response:
        def __init__(self, content):
            self.content = content

    client = SequenceRepositoryClient(email="user@example.org")
    requested_batches = []

    def fake_get(_url, params, **_kwargs):
        batch = params["id"].split(",")
        requested_batches.append(batch)
        if len(batch) > 1 or batch == ["SRR3"]:
            return Response(b"<EXPERIMENT_PACKAGE_SET><invalid></EXPERIMENT_PACKAGE_SET>")
        accession = batch[0]
        xml = (
            "<EXPERIMENT_PACKAGE_SET><EXPERIMENT_PACKAGE>"
            f'<RUN_SET><RUN accession="{accession}" total_spots="10" /></RUN_SET>'
            "</EXPERIMENT_PACKAGE></EXPERIMENT_PACKAGE_SET>"
        )
        return Response(xml.encode())

    monkeypatch.setattr(client, "_get", fake_get)
    records = [
        {"run_accession": "SRR1"},
        {"run_accession": "SRR2"},
        {"run_accession": "SRR3"},
    ]

    enriched = client.enrich_ncbi_records(records, batch_size=3)

    assert [record["run_accession"] for record in enriched] == [
        "SRR1",
        "SRR2",
        "SRR3",
    ]
    assert enriched[0]["metadata_status"] == "METADATA_RETRIEVED"
    assert enriched[1]["metadata_status"] == "METADATA_RETRIEVED"
    assert enriched[2]["metadata_status"] == "METADATA_RETRIEVAL_FAILED"
    assert "Malformed NCBI SRA XML" in enriched[2]["metadata_error"]
    assert requested_batches == [
        ["SRR1", "SRR2", "SRR3"],
        ["SRR1"],
        ["SRR2", "SRR3"],
        ["SRR2"],
        ["SRR3"],
    ]


def test_taxonomy_resolution_uses_synonyms_and_prefers_exact_scientific_name(monkeypatch):
    class Response:
        def __init__(self, text="", payload=None):
            self.text = text
            self.payload = payload

        def raise_for_status(self):
            return None

        def json(self):
            return self.payload

    class Session:
        headers = {}

        def __init__(self):
            self.responses = [
                Response("<eSearchResult><IdList><Id>999</Id><Id>562</Id></IdList></eSearchResult>"),
                Response(payload={"result": {
                    "uids": ["999", "562"],
                    "562": {"scientificname": "Escherichia coli"},
                    "999": {"scientificname": "Other species"},
                }}),
            ]

        def get(self, *_args, **_kwargs):
            return self.responses.pop(0)

    monkeypatch.setattr("pipeline.modules.discovery.time.sleep", lambda _seconds: None)
    client = SequenceRepositoryClient(email="user@example.org", session=Session())

    assert client.resolve_taxids(["Escherichia coli"])["Escherichia coli"] == 562


def test_unbounded_search_requires_explicit_all_organisms():
    client = SequenceRepositoryClient(email="test@example.org")

    try:
        client.search_ena([], False, "WGS", 10)
    except ValueError as exc:
        assert "explicitly enable all_organisms" in str(exc)
    else:
        raise AssertionError("Expected unbounded query guard")


def test_ncbi_http400_enrichment_batch_is_split_and_preserves_runs(monkeypatch):
    client = SequenceRepositoryClient(email="user@example.org")
    requested_batches = []

    def make_http_error(status_code):
        response = requests.Response()
        response.status_code = status_code
        response.url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        return requests.HTTPError(
            f"{status_code} Client Error",
            response=response,
        )

    def fake_get(_url, params, **_kwargs):
        batch = params["id"].split(",")
        requested_batches.append(batch)

        # SRR2 is the deliberately failing accession.
        if "SRR2" in batch:
            raise make_http_error(400)

        packages = "".join(
            (
                "<EXPERIMENT_PACKAGE>"
                f'<RUN_SET><RUN accession="{accession}" total_spots="10" '
                'total_bases="2500"/></RUN_SET>'
                "</EXPERIMENT_PACKAGE>"
            )
            for accession in batch
        )
        class Response:
            content = (
                "<EXPERIMENT_PACKAGE_SET>"
                + packages
                + "</EXPERIMENT_PACKAGE_SET>"
            ).encode()

        return Response()

    monkeypatch.setattr(client, "_get", fake_get)

    records = [
        {"run_accession": "SRR1"},
        {"run_accession": "SRR2"},
        {"run_accession": "SRR3"},
    ]

    enriched = client.enrich_ncbi_records(records, batch_size=3)

    assert [record["run_accession"] for record in enriched] == [
        "SRR1", "SRR2", "SRR3"
    ]

    assert enriched[0]["metadata_status"] == "METADATA_RETRIEVED"
    assert enriched[1]["metadata_status"] == "METADATA_RETRIEVAL_FAILED"
    assert "HTTP 400" in enriched[1]["metadata_error"]
    assert enriched[2]["metadata_status"] == "METADATA_RETRIEVED"

    assert requested_batches == [
        ["SRR1", "SRR2", "SRR3"],
        ["SRR1"],
        ["SRR2", "SRR3"],
        ["SRR2"],
        ["SRR3"],
    ]


def test_ncbi_http_non400_enrichment_error_is_propagated(monkeypatch):
    client = SequenceRepositoryClient(email="user@example.org")

    response = requests.Response()
    response.status_code = 503
    response.url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

    def fake_get(_url, _params, **_kwargs):
        raise requests.HTTPError("503 Service Unavailable", response=response)

    monkeypatch.setattr(client, "_get", fake_get)

    records = [
        {"run_accession": "SRR1"},
        {"run_accession": "SRR2"},
    ]

    with pytest.raises(requests.HTTPError, match="503"):
        client.enrich_ncbi_records(records, batch_size=2)


def test_ena_search_builds_geography_queries_correctly():
    from pipeline.modules.geography import (
        countries_for_continent,
        normalize_country_name,
    )

    class Response:
        text = "run_accession\n"
        headers = {}

        def raise_for_status(self):
            return None

    def capture_query(config):
        client = SequenceRepositoryClient()
        captured = {}

        def fake_get(_url, params, **_kwargs):
            captured["query"] = params["query"]
            return Response()

        client._get = fake_get
        records = client.search_ena(
            [470], False, "WGS", None, config=config
        )

        assert records == []
        return captured["query"]

    # Geography is filtered locally from sample-origin metadata.
    africa_query = capture_query({
        "geography": {"continent": "Africa"}
    })
    kenya_query = capture_query({
        "geography": {"countries": ["Kenya"]}
    })
    global_query = capture_query({})

    assert "country=" not in africa_query
    assert "country=" not in kenya_query
    assert "country=" not in global_query


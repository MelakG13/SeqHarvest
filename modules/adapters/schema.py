"""Standardized cross-repository record schema."""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field, fields
from typing import Any

DATA_TYPES = ("genome", "assembly", "raw_reads", "metadata")


@dataclass
class StandardRecord:
    # identity / provenance (repository-original values are never altered)
    repository: str = ""
    accession: str = ""                  # repository's own primary accession
    data_type: str = ""                  # genome | assembly | raw_reads
    sample_id: str = ""
    biosample_accession: str = ""
    bioproject_accession: str = ""
    sra_accession: str = ""
    experiment_accession: str = ""       # SRX/ERX/DRX
    study_accession: str = ""            # SRP/ERP/DRP
    sra_sample_accession: str = ""       # SRS/ERS/DRS
    assembly_accession: str = ""         # GCA_/GCF_
    genbank_accession: str = ""
    # biology
    pathogen: str = ""
    taxid: str = ""
    strain: str = ""
    host: str = ""
    isolation_source: str = ""
    sample_type: str = ""
    # geography / time
    country: str = ""                    # normalized
    country_raw: str = ""
    continent: str = ""
    collection_date: str = ""            # as provided (may be partial)
    submission_date: str = ""
    release_date: str = ""
    last_updated: str = ""
    # sequencing / assembly
    sequencing_platform: str = ""
    instrument_model: str = ""
    library_strategy: str = ""
    library_source: str = ""
    library_selection: str = ""
    read_type: str = ""                  # PAIRED | SINGLE | ""
    assembly_level: str = ""
    genome_length: int | None = None
    completeness: float | None = None
    ambiguous_fraction: float | None = None
    refseq_category: str = ""
    # access
    file_url: str = ""
    data_use_terms: str = ""
    # download state
    file_path: str = ""
    file_size: int | None = None
    checksum: str = ""                   # of the downloaded file(s)
    expected_checksum: str = ""          # md5 published by the repository before download (ENA fastq_md5)
    download_status: str = "NOT_ATTEMPTED"
    # dedup + traceability
    file_sha256: str = ""
    sequence_sha256: str = ""              # exact residues, order-independent
    sequence_sha256_normalized: str = ""   # case / U-T / strand normalized
    preferred: bool = False                 # designated download representative of its duplicate group
    duplicate_group_id: str = ""
    duplicate_basis: str = ""
    # how the record entered the results (never overwritten by another repository's copy)
    discovery_method: str = "query"       # query | reconciliation | bioproject_expansion | biosample_expansion
    discovery_detail: str = ""            # e.g. "located by run accession SRR1 found in ENA"
    # local classification of expanded-discovery records against the query (empty for ordinary query hits)
    match_status: str = ""                # confirmed | unconfirmed_missing_metadata | conflicting_metadata | outside_filters
    match_detail: str = ""
    raw_metadata: dict[str, Any] = field(default_factory=dict)

    def to_row(self, include_raw: bool = False) -> dict[str, Any]:
        row = asdict(self)
        raw = row.pop("raw_metadata")
        if include_raw:
            row["raw_metadata"] = json.dumps(raw, ensure_ascii=False, sort_keys=True)
        return row

    @classmethod
    def column_names(cls) -> list[str]:
        return [f.name for f in fields(cls) if f.name != "raw_metadata"]

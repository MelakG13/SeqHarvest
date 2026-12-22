"""Check one demonstration's output against the request that produced it (no network).

usage: python validation/check_demo.py RUN_DIR <the same filter arguments given to `pipeline.py genomes`>
Reports: records, unique samples/accessions, duplicate groups, files downloaded (+FASTA length check),
and the number of records OUTSIDE the requested geography or time window (must be 0)."""
import csv, gzip, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from modules.adapters import workflow
from modules.adapters.base import SearchQuery, passes_local_filters
from modules.adapters.schema import StandardRecord

run, rest = sys.argv[1], sys.argv[2:]
args = workflow.build_parser().parse_args(rest)
q = SearchQuery.from_config(workflow.load_config(args))
rows = list(csv.DictReader(open(f"{run}/metadata/standardized_metadata.tsv"), delimiter="\t"))
OTHER = {"submission_date", "last_updated", "platform", "library_strategy", "host", "isolation_source", "genome_length", "ambiguous_fraction", "completeness", "assembly_level", "refseq_only", "reference_only"}
SKIP_G = OTHER | {"collection_date"}
outside_geo, outside_date, ok = [], [], 0
for r in rows:
    rec = StandardRecord(repository=r["repository"], accession=r["accession"], data_type=r["data_type"] or "genome",
                         country=r["country"], collection_date=r["collection_date"])
    g = passes_local_filters(rec, q, skip=SKIP_G)
    d = passes_local_filters(rec, q, skip=OTHER | {"geography"})
    if not g: outside_geo.append((r["accession"], r["country"]))
    if not d: outside_date.append((r["accession"], r["collection_date"]))
summ = json.load(open(f"{run}/reports/retrieval_summary.json"))
files = [r for r in rows if r["download_status"] == "DOWNLOADED"]
mism = 0
for r in files:
    if r["data_type"] in ("genome", "assembly") and r["file_path"] and os.path.exists(r["file_path"]) and r["genome_length"]:
        with open(r["file_path"], "rb") as raw:
            gz = raw.read(2) == b"\x1f\x8b"
        n = sum(len(l.strip()) for l in (gzip.open if gz else open)(r["file_path"], "rt") if not l.startswith(">"))
        mism += n != int(float(r["genome_length"]))
out = {"run": run, "repository_status": {k: f"{v['status']}({v['records']})" for k, v in summ["repository_status"].items()},
       "records": len(rows), "unique_accessions": summ["unique_accessions"], "unique_samples": summ["unique_samples"],
       "duplicate_groups": summ["duplicate_groups"], "downloaded_files": len(files),
       "fasta_length_mismatches": mism, "outside_geography": len(outside_geo), "outside_time_window": len(outside_date),
       "countries": summ["by_country"], "errors": summ["repository_errors"]}
print(json.dumps(out, ensure_ascii=False))
sys.exit(1 if outside_geo or outside_date or mism else 0)

"""Synthetic scale test of the record store (no network). Usage: python validation/scale_check.py [N] [DB_PATH]"""
import os, resource, sys, tempfile, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from modules.adapters.schema import StandardRecord
from modules.adapters.store import RecordStore
from modules.adapters import workflow

n = int(sys.argv[1]) if len(sys.argv) > 1 else 1_000_000
path = sys.argv[2] if len(sys.argv) > 2 else os.path.join(tempfile.mkdtemp(), "scale.sqlite")
rss = lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
def rec(i):
    return StandardRecord(repository="ENA" if i % 2 else "NCBI", accession=f"ERR{i // 2:09d}", data_type="raw_reads",
                          sra_accession=f"ERR{i // 2:09d}", country="Kenya", collection_date="2020-01-01",
                          biosample_accession=f"SAMEA{i // 2:09d}", file_size=1000)   # every run appears in both repositories
st = RecordStore(path); t = time.time()
st.add_many((rec(i) for i in range(n)), "x"); print(f"insert  {n:>9,} rows {time.time()-t:7.1f}s  peak RSS {rss():.0f} MB")
t = time.time(); log_path = os.path.join(tempfile.mkdtemp(), "dedup.tsv"); st.group_duplicates(["ENA", "NCBI"], log_path=log_path); print(f"dedup   {sum(1 for _ in open(log_path))-1:>9,} members in groups {time.time()-t:7.1f}s  peak RSS {rss():.0f} MB")
t = time.time(); s = workflow.summarize(st, {}, workflow.SearchQuery(), [], {}); print(f"summary total={s['total_records']:,} unique_accessions={s['unique_accessions']:,} groups={s['duplicate_groups']:,} {time.time()-t:.1f}s")
t = time.time(); d = tempfile.mkdtemp(); workflow.write_outputs(__import__("pathlib").Path(d), st, [], s, "t")
print(f"output  tsv+csv+jsonl {time.time()-t:7.1f}s  peak RSS {rss():.0f} MB; db {os.path.getsize(path)/1e6:.0f} MB")

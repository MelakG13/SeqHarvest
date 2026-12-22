#!/usr/bin/env bash
# Five real-world demonstrations. Small, bounded downloads (MAX genomes per repository; reads: discovery only,
# unless READS_DOWNLOAD names one accession). Usage: [ONLY="3 4"] validation/run_demonstrations.sh [OUT_DIR]
set -u
PY="${PYTHON:-python3}"; OUT="${1:-${PIPELINE_OUTPUT_DIR:-$(cd .. && pwd)/pipeline_output}/validation_runs}"; MAX="${MAX:-5}"; BATCH="${ENA_BATCH:-200}"
cd "$(dirname "$0")/.."
run() {  # name; args...
  local name="$1"; shift
  [ -n "${ONLY:-}" ] && [[ " $ONLY " != *" ${name%%_*} "* ]] && return 0
  echo "=== $name ==="; mkdir -p "$OUT/$name"
  $PY pipeline.py genomes "$@" --max-results "$MAX" --output-dir "$OUT/$name/genomes" --yes > "$OUT/$name/genomes.log" 2>&1; echo "genomes exit=$?"
  $PY pipeline.py genomes "$@" --data-type raw_reads --repository reads --read-source ENA --library-strategy WGS \
     --ena-lookup-batch-size "$BATCH" --max-results 30 --output-dir "$OUT/$name/reads" --metadata-only > "$OUT/$name/reads.log" 2>&1; echo "reads exit=$?"
  # out-of-criteria check: any record outside the requested geography / time window is a failure
  for kind in genomes reads; do
    [ -f "$OUT/$name/$kind/metadata/standardized_metadata.tsv" ] && $PY validation/check_demo.py "$OUT/$name/$kind" "$@" \
      | tee -a "$OUT/checks.jsonl" | cut -c1-400
  done
}
run 1_abaumannii_africa   --organism "Acinetobacter baumannii" --continent Africa --data-type genome --data-type assembly
run 2_kpneumoniae_ethiopia --organism "Klebsiella pneumoniae" --country Ethiopia --data-type genome --data-type assembly
run 3_ecoli_europe         --organism "Escherichia coli" --continent Europe --data-type genome --data-type assembly --collection-start 2022-01 --collection-end 2022-12
run 4_measles_global       --organism "Measles morbillivirus" --global --data-type genome
run 5_sarscov2_asia        --taxid 2697049 --country Japan --country India --country Thailand --country Viet\ Nam --data-type genome --collection-start 2022-01 --collection-end 2022-12

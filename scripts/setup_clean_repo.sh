#!/usr/bin/env bash
# Turns this directory into a clean, pipeline-only Git repository. It does NOT commit or push.
#   bash scripts/setup_clean_repo.sh            plan + checks only (changes nothing, creates no .git)
#   bash scripts/setup_clean_repo.sh --apply    1) organize_repo.sh --apply   (moves clutter to _local_archive/)
#                                               1b) optionally moves results/research folders out of the checkout
#                                               2) moves the old .git to _local_archive/previous_git_repository/.git
#                                               3) verifies what Git would track (in a throw-away git dir)
#                                               4) only if clean: git init, git add, prints staged list and size, STOPS.
# Nothing is deleted. Research data stays where it is and is ignored by .gitignore.
set -euo pipefail
cd "$(dirname "$0")/.."
APPLY=0; [ "${1:-}" = "--apply" ] && APPLY=1
[ -f pipeline.py ] && [ -d modules ] && [ -f .gitignore ] || { echo "run from the pipeline directory (pipeline.py, modules/, .gitignore expected)" >&2; exit 2; }
command -v git >/dev/null || { echo "git is required" >&2; exit 2; }

ALLOWED_TOP=".github .gitignore CHANGELOG.md CITATION.cff CONFIGURATION.md CONTRIBUTING.md DATABASES.md LICENSE README.md TROUBLESHOOTING.md USER_GUIDE.md __init__.py __main__.py benchmarks config.yaml containers data docs download_illumina_paired_end.py modules nextflow pipeline.py profiles pyproject.toml requirements.txt scripts tests validation"
BANNED='(\.(fastq|fq|fasta|fa|fna|faa|gbk|gff3?|sra|sralite|bam|cram|vcf|sqlite3?|db|part|corrupt|zip|tar|gz|sif|log|bak|key|pem)$|(^|/)\.env|(^|/)(short_reads|long_reads|cache|metadata|results|reports|logs|downloads|sra_cache|_local_archive|_to_delete|work)/)'
MAX_BYTES=$((5*1024*1024))

verify() {   # prints problems, returns non-zero if any. Uses a temporary git dir: no .git is created here.
  local gd; gd=$(mktemp -d); trap 'rm -rf "$gd"' RETURN
  git --git-dir="$gd" init -q
  git --git-dir="$gd" --work-tree=. add -A 2>/dev/null
  git --git-dir="$gd" --work-tree=. ls-files -z > "$gd/list0"
  tr '\0' '\n' < "$gd/list0" > "$gd/list"
  local bad=0 n; n=$(wc -l < "$gd/list")
  echo "Git would track $n files."
  # shellcheck disable=SC2086
  while IFS= read -r f; do
    top="${f%%/*}"; case " $ALLOWED_TOP " in *" $top "*) ;; *) echo "  NOT ALLOWED at top level: $f"; bad=1;; esac
    if printf '%s\n' "$f" | grep -Eq "$BANNED" && ! printf '%s\n' "$f" | grep -Eq '^tests/data/'; then echo "  DATA/RUNTIME-LIKE: $f"; bad=1; fi
    sz=$(stat -c %s -- "$f" 2>/dev/null || stat -f %z -- "$f"); [ "$sz" -gt "$MAX_BYTES" ] && { echo "  TOO LARGE ($sz bytes): $f"; bad=1; }
  done < "$gd/list"
  for must in pipeline.py pyproject.toml config.yaml LICENSE README.md modules/resources.py nextflow/main.nf containers/Dockerfile .github/workflows/ci.yml; do
    grep -qx "$must" "$gd/list" || { echo "  MISSING from tracked set: $must"; bad=1; }
  done
  return $bad
}

echo "== Plan =="
bash scripts/organize_repo.sh | sed 's/^/  /'
[ -d .git ] && { echo "  existing .git would move to _local_archive/previous_git_repository/.git"; bash scripts/organize_repo.sh --git-report | sed 's/^/  /'; }
if [ $APPLY -eq 0 ]; then echo; echo "Dry run: nothing changed. Re-run with --apply."; exit 0; fi

echo; read -r -p "Apply the plan above (moves only, no deletions)? Type YES: " ans; [ "$ans" = YES ] || { echo aborted; exit 1; }
bash scripts/organize_repo.sh --apply
if [ -d .git ]; then bash scripts/organize_repo.sh --archive-git --apply --yes; fi

echo
echo "Existing runtime/research folders still inside the checkout (ignored by Git, but results should live outside):"
bash scripts/organize_repo.sh --relocate-data | sed 's/^/  /'
read -r -p "Move them out now (instant on the same disk, nothing deleted)? Type YES, or press Enter to skip: " ans2
if [ "$ans2" = YES ]; then bash scripts/organize_repo.sh --relocate-data --apply; else echo "Skipped. Later:  bash scripts/organize_repo.sh --relocate-data --apply"; fi

echo; echo "== Verifying what Git would track =="
if ! verify; then echo; echo "STOPPED: fix the items above (no repository was created)." >&2; exit 1; fi
echo "Verification passed."

git init -q -b main 2>/dev/null || { git init -q; git checkout -q -b main; }
git add -A
echo; echo "== Staged files ($(git diff --cached --name-only | wc -l)) =="
git diff --cached --name-only
bytes=0; while IFS= read -r f; do bytes=$((bytes + $(stat -c %s -- "$f"))); done < <(git diff --cached --name-only)
echo; echo "Total size of staged files: $bytes bytes (~$((bytes/1024)) KiB)"
echo "On-disk size of the new .git: $(du -sh .git | cut -f1)"
echo; echo "NOT committed. When you have reviewed the list:"
echo "  git commit -m 'Initial commit: universal pathogen data retrieval pipeline'"
echo "  bash scripts/verify_clone.sh      # clones the commit into a temp dir, installs it, runs the tests"

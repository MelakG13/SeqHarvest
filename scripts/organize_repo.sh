#!/usr/bin/env bash
# Separates source from local material. NEVER deletes: everything is MOVED into ./_local_archive/ keeping its
# relative path. Dry-run by default.
#   scripts/organize_repo.sh            show what would happen
#   scripts/organize_repo.sh --apply    do it
#   scripts/organize_repo.sh --git-report            read-only: what the existing .git tracks (size, data files)
#   scripts/organize_repo.sh --archive-git --apply   OPTIONAL, separate: move .git into the archive (see below)
#   scripts/organize_repo.sh --relocate-data [--dest DIR] [--apply]   move existing runtime/research folders OUT of the
#                                                    checkout (default DIR: <checkout>/../pipeline_output/legacy_data)
# Research data (short_reads/ long_reads/ cache/ metadata/ results/ reports/ logs/ data/cache data/reports) is
# never touched; .gitignore keeps it out of Git.
set -euo pipefail
cd "$(dirname "$0")/.."
ARCH=_local_archive
APPLY=0; GITREPORT=0; ARCHGIT=0; ASSUME_YES=0; RELOCATE=0; DEST=""
shift_next=0
for a in "$@"; do if [ "$shift_next" = 1 ]; then DEST="$a"; shift_next=0; continue; fi; case "$a" in
  --apply) APPLY=1;; --git-report) GITREPORT=1;; --archive-git) ARCHGIT=1;; --yes) ASSUME_YES=1;; --relocate-data) RELOCATE=1;; --dest) shift_next=1;;
  -h|--help) sed -n 2,12p "$0"; exit 0;; *) echo "unknown option $a" >&2; exit 2;; esac; done

if [ $GITREPORT -eq 1 ]; then
  [ -d .git ] || { echo "no .git directory"; exit 0; }
  echo "commits:"; git log --oneline | head
  echo "tracked files: $(git ls-files | wc -l)"
  echo "tracked sequence files: $(git ls-files | grep -Ec '\.(fastq|fq|fasta|fa|fna)(\.gz)?$' || true)"
  du -sh .git 2>/dev/null
  echo "A repository that tracks research data stores a second copy of it inside .git/objects."
  echo "Originals in the working tree are unaffected. See --archive-git."
  exit 0
fi

if [ $RELOCATE -eq 1 ]; then
  DEST="${DEST:-$(cd .. && pwd)/pipeline_output/legacy_data}"
  case "$DEST/" in "$PWD/"*) echo "destination must be outside $PWD" >&2; exit 2;; esac
  echo "Moving runtime/research folders out of the checkout to: $DEST   (moves only; same filesystem required)"
  mkdir -p "$(dirname "$DEST")"; base="$(dirname "$DEST")"
  for d in results reports logs cache metadata short_reads long_reads downloads sra_cache validation_runs out tmp data/cache data/reports; do
    [ -d "$d" ] && [ ! -L "$d" ] || continue
    if [ "$(stat -c %d "$d")" != "$(stat -c %d "$base")" ]; then echo "SKIP $d: $DEST is on another filesystem (a move would copy it); choose --dest on the same disk" ; continue; fi
    if [ $APPLY -eq 1 ]; then mkdir -p "$DEST/$(dirname "$d")"; [ -e "$DEST/$d" ] && { echo "SKIP $d: $DEST/$d exists"; continue; }; mv -- "$d" "$DEST/$d"; echo "moved  $d -> $DEST/$d"
    else echo "would move  $d ($(du -sh "$d" 2>/dev/null | cut -f1)) -> $DEST/$d"; fi
  done
  [ $APPLY -eq 1 ] || echo "Dry run. Add --apply. Scripts of yours that use these folders by relative path will need the new location."
  exit 0
fi

mv_one() {  # path
  local p="$1"; [ -e "$p" ] || [ -L "$p" ] || return 0
  local dest="$ARCH/$p"
  if [ $APPLY -eq 1 ]; then
    mkdir -p "$(dirname "$dest")"
    [ -e "$dest" ] && dest="$dest.$(date +%Y%m%d%H%M%S)"
    mv -- "$p" "$dest"; echo "moved  $p -> $dest"
  else echo "would move  $p -> $dest"; fi
}

if [ $ARCHGIT -eq 1 ]; then
  [ -d .git ] || { echo "no .git directory"; exit 0; }
  echo "Moves .git to $ARCH/previous_git_repository/.git (nothing is deleted; 'mv' on one filesystem is instant and needs no space)."
  echo "Afterwards the directory is not a Git repository; run 'git init' yourself when ready, with the new .gitignore."
  if [ $APPLY -eq 1 ]; then
    [ $ASSUME_YES -eq 1 ] || { read -r -p "Type YES to move .git into the archive: " ans; [ "$ans" = YES ] || { echo aborted; exit 1; }; }
    D="$ARCH/previous_git_repository"; [ -e "$D/.git" ] && { echo "$D/.git already exists; not overwriting" >&2; exit 1; }
    mkdir -p "$D"; mv .git "$D/.git"; echo "moved .git -> $D/.git"
  else echo "would move  .git -> $ARCH/previous_git_repository/.git  (add --apply to do it)"; fi
  exit 0
fi

# 1. install the CI workflow from the staged text copy
if [ -f github-ci.yml.txt ] && [ ! -f .github/workflows/ci.yml ]; then
  if [ $APPLY -eq 1 ]; then mkdir -p .github/workflows; cp github-ci.yml.txt .github/workflows/ci.yml; echo "installed .github/workflows/ci.yml"
  else echo "would install .github/workflows/ci.yml from github-ci.yml.txt"; fi
fi
[ -f github-ci.yml.txt ] && [ -f .github/workflows/ci.yml -o $APPLY -eq 0 ] && mv_one github-ci.yml.txt

# 1b. the second audit lives on as docs/AUDIT.md; the root copy is archived
[ -f docs/AUDIT.md ] && [ -f AUDIT2_20261218.md ] && mv_one AUDIT2_20261218.md

# 2. accidental files (shell redirects that captured 'less' help output); verified identical before moving
for f in ./-la ./covery_provider_pages* ./h_expired_history*; do
  [ -f "$f" ] && mv_one "${f#./}"
done

# 3. backups, scratch and old reports at the top level
for f in pipeline.py.bak pipeline.py.before_* config.yaml.before_* README.md.before_* pyproject.toml.before_* \
         cleanup_review.sh AUDIT_20261218.md LIVE_VALIDATION.md CLEANUP_MANIFEST.md INSTALLATION.md \
         _to_delete .cleanup-quarantine .pytest_cache __pycache__; do
  for m in $f; do mv_one "$m"; done
done

# 4. backups and caches inside source directories (data directories are never searched)
for d in modules profiles tests nextflow containers docs validation benchmarks data; do
  [ -d "$d" ] || continue
  while IFS= read -r p; do mv_one "$p"; done < <(find "$d" \( -path "$d/cache" -o -path "$d/reports" \) -prune -o \
      \( -name '*.bak' -o -name '*.before_*' -o -name '*.pre_*' -o -name '__pycache__' \) -print | sort)
done

# 5. legacy modules with no importers (checked here, not assumed)
for m in searcher validator metadata_curator reporter african_countries downloader; do
  f="modules/$m.py"; [ -f "$f" ] || continue
  users=$(grep -rEl "(from|import)[[:space:]]+(\.|modules\.|\.\.)?$m([[:space:]]|$|,)|from[[:space:]]+\.[[:space:]]+import[[:space:]].*\b$m\b" \
        --include='*.py' --exclude-dir=_local_archive --exclude-dir=short_reads --exclude-dir=long_reads --exclude-dir=cache --exclude-dir=.git \
        --exclude-dir=_to_delete --exclude-dir=.cleanup-quarantine \
        --exclude=searcher.py --exclude=validator.py --exclude=metadata_curator.py --exclude=reporter.py \
        --exclude=african_countries.py --exclude=downloader.py . 2>/dev/null || true)
  if [ -n "$users" ]; then echo "KEEP $f (imported by: $users)"; else mv_one "$f"; fi
done

echo
[ $APPLY -eq 1 ] && echo "Done. Nothing was deleted; review $ARCH/ and delete it yourself when satisfied." \
                 || echo "Dry run only. Re-run with --apply."
echo "Run 'scripts/organize_repo.sh --git-report' to see whether an existing .git tracks research data."

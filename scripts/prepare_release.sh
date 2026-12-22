#!/usr/bin/env bash
# Release preparation. DRY RUN BY DEFAULT: prints what it would do and changes nothing.
#   bash scripts/prepare_release.sh            # plan only
#   bash scripts/prepare_release.sh --apply    # perform the moves below
# It never deletes anything, never touches git history, never commits or pushes.
#
# Steps (all are moves, so every one is reversible):
#  1. modules/metadata_schema.json -> _local_archive/release_prep_<date>/  (only if nothing references it)
#  2. (profiles/ is left in place; see the note it prints)
#  3. old Git history: _local_archive/previous_git_repository/ is reported with its size; moving it OUTSIDE
#     the project (so it can never be staged) is offered as a command to run yourself, because of its size.
set -euo pipefail
cd "$(dirname "$0")/.."
APPLY=0; [ "${1:-}" = "--apply" ] && APPLY=1
STAMP=$(date +%Y%m%d)
ARCH="_local_archive/release_prep_${STAMP}"
run() { if [ "$APPLY" = 1 ]; then echo "+ $*"; "$@"; else echo "[plan] $*"; fi; }

echo "== 1. modules/metadata_schema.json"
if [ -f modules/metadata_schema.json ]; then
  if grep -rIn --exclude-dir=_local_archive --exclude-dir=.git --exclude-dir=__pycache__ --exclude=prepare_release.sh "metadata_schema" . >/dev/null 2>&1; then
    echo "  still referenced somewhere: NOT moved. References:"; grep -rIn --exclude-dir=_local_archive --exclude-dir=.git --exclude-dir=__pycache__ --exclude=prepare_release.sh "metadata_schema" . | head
  else
    echo "  unreferenced by code, tests, docs and configs"
    run mkdir -p "$ARCH/modules"; run mv modules/metadata_schema.json "$ARCH/modules/metadata_schema.json"
  fi
else echo "  already gone"; fi

echo "== 2. example profiles: NOT moved by this script (profiles/ is referenced by tests, pyproject packaging and 5 docs; relocating it to examples/profiles/ is a separate, reviewed change)"
echo "== 3. old Git history inside the project"
if [ -d _local_archive/previous_git_repository ]; then
  du -sh _local_archive/previous_git_repository
  echo "  It is ignored by .gitignore but still lives inside the project. Recommended (run yourself, same filesystem => instant):"
  echo "    mkdir -p ../pipeline_old_git_archive && mv _local_archive/previous_git_repository ../pipeline_old_git_archive/"
  echo "  Do not delete it until you have verified (git -C <archive> fsck) that nothing is needed from it."
else echo "  not present inside the project"; fi
echo "== 4. stray backup outside the project"
[ -d ../_local_archive/backup_before_multirepo_20261219 ] && echo "  ../_local_archive/backup_before_multirepo_20261219 exists; the same backup is inside _local_archive/ of the project (compare with: diff -rq). Remove it yourself after comparing." || echo "  not present"

[ "$APPLY" = 1 ] || echo "(plan only: re-run with --apply)"

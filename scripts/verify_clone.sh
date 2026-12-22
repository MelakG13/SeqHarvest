#!/usr/bin/env bash
# After the first commit: proves the repository is independently cloneable and installable, using only committed files.
set -euo pipefail
cd "$(dirname "$0")/.."
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
git clone -q . "$T/clone"
python3 -m venv "$T/venv"
"$T/venv/bin/pip" -q install "$T/clone[test]"
( cd "$T/clone" && "$T/venv/bin/python" -m pytest -q -p no:cacheprovider )
( cd "$T" && "$T/venv/bin/seqharvest" --help >/dev/null && "$T/venv/bin/universal-wgs" --help >/dev/null && echo "seqharvest + universal-wgs OK" )
( cd "$T/clone" && "$T/venv/bin/python" pipeline.py resources --simulate 8:16 >/dev/null && echo "resources OK" )
( cd "$T/clone" && "$T/venv/bin/python" pipeline.py genomes --help >/dev/null && echo "genomes OK" )
echo "Clone + install + tests passed."

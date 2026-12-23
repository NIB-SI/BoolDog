#!/usr/bin/env bash
# Run the tutorials in place, including the cells that need Cytoscape (CI skips those), e.g.
# before a release. See CONTRIBUTING.md.
#
# Usage: ./run-tutorials.sh [notebook ...]   (default: all tutorial-*.ipynb)
set -euo pipefail
cd "$(dirname "$0")"

curl -sf -m 5 http://127.0.0.1:1234/v1/version > /dev/null \
    || { echo "Cytoscape is not running (no answer on port 1234)." >&2; exit 1; }

notebooks=("$@")
[ ${#notebooks[@]} -eq 0 ] && notebooks=(tutorial-*.ipynb)
for nb in "${notebooks[@]}"; do
    echo "Running $nb"
    jupyter execute --inplace --kernel_name=python3 --timeout=1800 "$nb"
done

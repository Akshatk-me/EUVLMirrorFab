#!/usr/bin/env bash
# Refresh the report's figures from the study scripts, then open it locally.
#
# report/index.html is the source of record for the project report. It expects
# its figures at report/fig/, which are copies of results/figures/ (gitignored,
# because they regenerate). Run the studies first if the numbers have changed.
set -euo pipefail
cd "$(dirname "$0")/.."
for s in studies/0[1-5]_*.py; do
  echo "== $s"; python "$s" >/dev/null
done
mkdir -p report/fig && cp results/figures/*.png report/fig/
echo "report/index.html refreshed ($(ls report/fig | wc -l) figures)"

#!/usr/bin/env bash
# Rebuild the report in both renditions from the study scripts.
#
#   report/index.html  - web rendition, read in a browser
#   report/report.pdf  - LaTeX rendition, 22 pp, for submission
#
# Both embed the figures in report/fig/, which are generated WITHOUT the
# conditions baked into the image: each rendition states them in its own
# caption, and two captions on one figure collide. The captioned set in
# results/figures/ is for standalone use, where a loose PNG has to carry its
# own conditions or it becomes unreadable later (see studies/README.md).
#
# Both sets come from the same scripts; only EUVML_FIG_CAPTION differs.
set -euo pipefail
cd "$(dirname "$0")/.."

echo "== studies -> results/figures (captioned, standalone)"
for s in studies/0[1-5]_*.py; do echo "   $s"; python "$s" >/dev/null; done

echo "== studies -> report/fig (uncaptioned, for both renditions)"
mkdir -p report/fig
for s in studies/0[1-5]_*.py; do
  echo "   $s"
  EUVML_FIGDIR="$PWD/report/fig" EUVML_FIG_CAPTION=0 python "$s" >/dev/null
done

echo "== latex"
if ( cd report && latexmk -pdf -interaction=nonstopmode report.tex >build.log 2>&1 ); then
  echo "   report/report.pdf ($(pdfinfo report/report.pdf | awk '/^Pages/{print $2}') pages)"
else
  echo "   LaTeX FAILED - see report/build.log" >&2; exit 1
fi

echo "done: $(ls report/fig/*.png | wc -l) figures"

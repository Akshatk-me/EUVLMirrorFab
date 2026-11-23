#!/usr/bin/env bash
# Convert each PDF in lit/ to searchable text once, then grep the text.
#
# Same convention as the BTPII project: lit/.text/<basename>.txt, built with
# `pdftotext -layout` so tables and figure captions keep their shape. Existing
# .txt files are left alone; delete one to force a reconvert.
#
#   ./scripts/lit_to_text.sh
#
# Needs poppler-utils, which flake.nix provides. The .text/ directory is
# gitignored: it is regenerable, and the PDFs are the sources of record.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p lit/.text
shopt -s nullglob
for f in lit/*.pdf; do
  out="lit/.text/$(basename "$f" .pdf).txt"
  if [ -f "$out" ]; then
    echo "skip   $out"
  else
    pdftotext -layout "$f" "$out"
    echo "wrote  $out  ($(wc -l <"$out") lines)"
  fi
done

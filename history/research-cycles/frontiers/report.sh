#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=$(mktemp -d)
export SOURCE_DATE_EPOCH=1797667200
pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$out" report.tex >"$out/run.log" || { tail -40 "$out/run.log"; exit 1; }
grep -E 'Overfull|Output written' "$out/run.log" || true
cp "$out/report.pdf" report.pdf

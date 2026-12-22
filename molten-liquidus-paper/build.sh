#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export TZ=UTC SOURCE_DATE_EPOCH=1797886800 FORCE_SOURCE_DATE=1
for file in "$@"; do
    for pass in 1 2; do pdflatex -interaction=nonstopmode -halt-on-error "$file.tex" > "$file.build.log"; done
    grep 'Output written' "$file.log"
    if grep -E 'Overfull|undefined references|Citation .* undefined|^!' "$file.log"; then exit 1; fi
done

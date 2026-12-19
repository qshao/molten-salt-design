#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
build=$(mktemp -d)
export MPLCONFIGDIR="$build"
mkdir -p results
python3 -S audit.py > reference_audit.csv
python3 -S structure.py
for study in sharing patches capacity spectral ternary_check plot_reduction; do
    python3 "$study.py"
done
python3 -m unittest -v
if [[ "${1:-}" != "--no-tex" ]]; then
    for pass in 1 2; do
        pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$build" reduction.tex > "$build/build.log"
    done
    cp "$build/reduction.pdf" .
    printf 'TeX output retained in %s\n' "$build"
fi

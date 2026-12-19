#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
build=$(mktemp -d)
export MPLCONFIGDIR="$build"
mkdir -p results
for study in compare response checks loops stress_loops offsets asymmetry figures; do
    python3 "$study.py"
done
python3 -m unittest -v
if [[ "${1:-}" != "--no-tex" ]]; then
    for pass in 1 2; do
        pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$build" connectivity.tex > "$build/build.log"
    done
    cp "$build/connectivity.pdf" .
    printf 'TeX logs retained in %s\n' "$build"
fi

#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
export MPLCONFIGDIR="${MPLCONFIGDIR:-$(mktemp -d)}"
if [ "${1:-}" = "--full" ]; then
    python run_grid.py
    python asymmetry.py
    python matched_spectra.py
fi
for study in vapors response bounds methods composition exchange envelope sensitivity validation positivity hull independent_bound adversary box_check
do
    echo "Running $study"
    python "$study.py"
done
bash analyze.sh
python centering.py
python test_contrast.py
pdflatex -halt-on-error -interaction=nonstopmode report.tex
pdflatex -halt-on-error -interaction=nonstopmode report.tex

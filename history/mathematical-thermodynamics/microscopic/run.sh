#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export MPLCONFIGDIR="${MPLCONFIGDIR:-${TMPDIR:-/tmp}/molthermo-microscopic-mpl}"
export PYTHONDONTWRITEBYTECODE=1
for module in induction budget raw_bound sym binary explore stationary contact transfer ternary stress coexistence conflict alkali heavy analysis fusion_bound walk orient pairing motif alternatives convex phase_check rotor_bound separate four shape_proof verify; do
    printf '\nRunning %s\n' "$module"
    python3 "$module.py"
done
python3 figures.py
if [[ "${1:-}" != "--no-tex" ]]; then
    pdflatex -interaction=nonstopmode -halt-on-error report.tex > report.build
    pdflatex -interaction=nonstopmode -halt-on-error report.tex >> report.build
fi

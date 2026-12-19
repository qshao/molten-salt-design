#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ $# -gt 1 || ("${1:-}" != "" && "${1:-}" != "--no-tex") ]]; then
    echo "Use bash reproduce.sh [--no-tex]" >&2
    exit 2
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
export PYTHONDONTWRITEBYTECODE=1
build=$(mktemp -d)
export MPLCONFIGDIR="$build/mpl"
export SOURCE_DATE_EPOCH=1797437015
export FORCE_SOURCE_DATE=1
echo "Temporary build files in $build"
python -c 'import sys, numpy, scipy, mpmath, matplotlib; print(sys.version.split()[0], numpy.__version__, scipy.__version__, mpmath.__version__, matplotlib.__version__); sys.exit(0 if __debug__ else "Disable Python optimizations to retain arithmetic checks")'
for run in intervals response oscillation population scores independent calvet scenario tail robust shapes scenario_shapes certify field_bound anchored_bound envelope activity historical heavy_transfer transfer_limits uncertainty discriminate peak_test kf_contrast draw_study; do
    echo "Running $run.py"
    python "$run.py"
done
python -m unittest -q
if [[ "${1:-}" != "--no-tex" ]]; then
    for pass in 1 2; do
        pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$build" report.tex >"$build/pass-$pass.log" || { tail -n 24 "$build/pass-$pass.log"; exit 1; }
    done
    if grep -E 'Overfull|^!|LaTeX Warning:' "$build/pass-2.log"; then
        echo "Review report.tex layout or references" >&2
        exit 1
    fi
    cp "$build/report.pdf" report.pdf
fi
echo 'Study calculations and checks completed.'

#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p results
if [[ $# -gt 1 || ( "${1:-}" != "--no-tex" && "${1:-}" != "" && "${1:-}" != "--numbers" ) ]]; then
    echo "Use bash reproduce.sh [--numbers|--no-tex]" >&2
    exit 2
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
export PYTHONDONTWRITEBYTECODE=1
build=$(mktemp -d)
export MPLCONFIGDIR="$build/mpl" SOURCE_DATE_EPOCH=1797519000 FORCE_SOURCE_DATE=1
echo "Temporary build directory $build"
python -c 'import sys,numpy,scipy; print(sys.version.split()[0],numpy.__version__,scipy.__version__);sys.exit(0 if __debug__ else "Run without -O to keep the proof checks enabled")'
for step in ladder35 search35 motifs35 tree35 validation35; do
    echo "Running $step.py"
    python "$step.py"
done
python -m unittest -q test35
if [[ "${1:-}" != "--numbers" ]]; then
    python plot35.py
fi
if [[ "${1:-}" == "" ]]; then
    for pass in 1 2; do
        pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$build" report.tex >"$build/pass-$pass.log" || { tail -n 25 "$build/pass-$pass.log"; exit 1; }
    done
    if grep -E 'Overfull|^!|LaTeX Warning:' "$build/pass-2.log"; then
        echo "Review report.tex layout and references" >&2
        exit 1
    fi
    [[ "$(pdfinfo "$build/report.pdf" | awk '/^Pages:/ {print $2}')" == 5 ]]
    cp "$build/report.pdf" report.pdf
fi
echo "Completed the calculations and checks."

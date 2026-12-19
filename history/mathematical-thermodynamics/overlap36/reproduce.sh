#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p results
mode="${1:---full}"
if (( $# > 1 )); then echo "Expected one optional flag" >&2; exit 2; fi
case "$mode" in
    --numbers|--figures|--tables|--check|--full) ;;
    *) echo "Use bash reproduce.sh [--numbers|--figures|--tables|--check|--full]" >&2; exit 2 ;;
esac
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
build=$(mktemp -d)
export MPLCONFIGDIR="$build/mpl" SOURCE_DATE_EPOCH=1797539100 FORCE_SOURCE_DATE=1
echo "Temporary build directory $build"
python -c 'import sys,numpy,scipy;print(sys.version.split()[0],numpy.__version__,scipy.__version__);sys.exit(0 if __debug__ else "Use Python without -O for numerical checks")'
run_step() {
    echo "$(date -u)  $*"
    python "$@"
}
if [[ "$mode" != "--figures" && "$mode" != "--check" ]]; then
    for entry in solids36 search36 validation36 curves36 bounds36 conflict36 solution36 cage36 experiment36 orientation36 gates36 solid_shape36 smooth36 certificate36 shape36 multi36 cubic36 events36 third36 rubidium36 rb_limits36 compatible36 fullbound36 audit36 topology36 selection36 ten36 dual36 checkdual36 neighbor36 association36 budget36 cluster_checks36 volume36 volume_stress36 enclose36 arrests36 recheck36 fourth36 gradient36 coexist36 combine36 grade36 hull36 adaptive36 draw36 readout36 host36; do
        run_step "$entry.py"
    done
    run_step sensitivity36.py
    run_step sensitivity36.py --smooth
    run_step robust36.py
    run_step permutation36.py
    run_step stress36.py
fi
if [[ "$mode" == "--tables" ]]; then
    exit 0
fi
python -m unittest -q test36
if [[ "$mode" == "--full" || "$mode" == "--figures" ]]; then
    run_step plot36.py
    run_step browse36.py
    for pass in 1 2; do
        pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$build" report.tex >"$build/pass-$pass.log" || { tail -n 25 "$build/pass-$pass.log"; exit 1; }
    done
    if grep -E 'Overfull|^!|LaTeX Warning:' "$build/pass-2.log"; then
        echo "Review report.tex layout and references" >&2
        exit 1
    fi
    cp "$build/report.pdf" report.pdf
fi
echo "Completed the requested calculations and checks."

#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/moltencycles"
for i in 1 2 3; do sha256sum --quiet -c "cycle$i.sha256"; done
(cd .. && sha256sum --quiet -c research-cycles/frozen.sha256)
run_panel() {
    python "$1" curves &
    local curves_pid=$!
    python "$1" tests &
    local tests_pid=$!
    python "$1"
    wait "$tests_pid"
    wait "$curves_pid"
}
run_panel cycle4/lab.py
python cycle4/folds.py
python cycle4/events.py
python cycle5/bounds.py
python cycle5/certificate.py
python cycle5/support.py
python cycle5/crossings.py
run_panel cycle5/modes.py
python cycle6/degrees.py
python cycle6/refine.py
python cycle6/tree.py
run_panel cycle6/finalists.py
python cycle6/contrast.py
python cycle6/verify.py
python cycle6/figure.py

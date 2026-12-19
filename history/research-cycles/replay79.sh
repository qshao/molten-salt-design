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
run_panel cycle7/curvature.py
python cycle7/probe.py
run_panel cycle8/edges.py
python cycle9/search.py
python cycle9/compact.py
run_panel cycle9/checks.py
python cycle9/ablate.py
python cycle9/verify79.py
python cycle9/figure79.py

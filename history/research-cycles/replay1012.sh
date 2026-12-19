#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/mol1012"
for i in 1 2 3; do sha256sum --quiet -c "cycle$i.sha256"; done
(cd .. && sha256sum --quiet -c research-cycles/frozen.sha256)
python cycle10/response.py
python cycle10/threshold.py
python cycle10/activities.py
for p in cycle11/moments.py cycle12/loops.py; do
    python "$p" curves &
    curve_pid=$!
    python "$p" tests &
    test_pid=$!
    python "$p"
    wait "$test_pid"
    wait "$curve_pid"
    if [[ "$p" == cycle11/* ]]; then python cycle11/certify.py; fi
done
python cycle12/loops.py extra
python cycle12/challenge.py
python cycle12/spectrum.py
python cycle12/withhold.py
python cycle12/verify.py
python cycle12/figure.py

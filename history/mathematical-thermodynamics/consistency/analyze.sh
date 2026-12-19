#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
export MPLCONFIGDIR="${MPLCONFIGDIR:-$(mktemp -d)}"
for study in summarize window_design curvature drift_design existing four_points combined figures
do
    echo "Running $study"
    python "$study.py"
done

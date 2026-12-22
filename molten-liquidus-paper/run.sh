#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
export MPLCONFIGDIR="$(mktemp -d)"
unset PYTHONOPTIMIZE
for script in analysis bounds evidence threshold heat attainment selection sensitivity caloric_limits alternatives angular source_effects stability proof_audit conditional mechanism figures graphical seam_check check; do
    python -W error "$script.py"
done
bash build.sh manuscript supporting

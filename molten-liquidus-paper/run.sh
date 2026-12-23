#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
export MPLCONFIGDIR="$(mktemp -d)"
unset PYTHONOPTIMIZE
for script in analysis bounds evidence threshold heat attainment selection sensitivity caloric_limits alternatives angular source_effects stability proof_audit conditional mechanism equilibria motion seam_check experimental_order order_check paper_data check dft_replay dft_check molecular_checks reference_sensitivity mechanism_tests figures response_bounds activity_response phase_example literature/compare literature/verify graphical paper_check; do
    python -W error "$script.py"
done
bash build.sh manuscript supporting

#!/usr/bin/env bash
# Run from the cycle2 directory. The selected worksheet inputs are bundled.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/moltencycles}"
for p in validate face_exchange shapes phases historical ordering_lr local_curvature anisotropy trough_exclusion interval41 strip cross_strip insertion environments audit_local physical_screen auxiliary local_tests ablation grouped transfer hull41 selector41 dry41 gradient primary_vapor vapor_ratio mixed_vapor pressure_dual gas_robustness supporting_vapor shell_limits compartment check_compartment shell_box check41 plot41; do
    printf '%s  %s\n' "$(date -u '+%H:%M:%S')" "$p"
    python "$p.py"
done

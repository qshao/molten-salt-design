#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/moltencycles}"
for p in source42 limits42 boxes42 all42 verify42 sp42 value42 support42 witness42 \
         conserved42 testbalance42 checks42 chloride_source42 chloride_score42 chloride_check42 probe42 \
         path42 score_network42 shared42 basin42 conflict42 transfer42 direction42 challenge42 \
         certify42 invariant_check42 liquid_bound42 fractions42 stable42 derivative42 dilute42 \
         section42 heat42 caloric42 activity42 controls42 group42 branch42 latent42 resolution42 design42 plot42; do
    printf '%s  %s\n' "$(date -u '+%H:%M:%S')" "$p"
    python "$p.py"
done

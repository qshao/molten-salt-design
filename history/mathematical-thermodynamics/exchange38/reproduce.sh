#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for script in basis guard screen feasibility convex audit uncertain fourth verify figures; do
    echo "Running $script"
    python "$script.py"
done

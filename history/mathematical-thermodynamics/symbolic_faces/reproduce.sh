#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p results
python -c 'import sys;sys.exit(0 if __debug__ else "Run with assertions enabled")'
python search32.py
python assemble32.py

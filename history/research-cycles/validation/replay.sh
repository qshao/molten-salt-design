#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p results
python audit.py
python validate_pairs.py
python bound_lkc.py
python directional.py
python extension.py
python compare.py
python controls.py
python figure.py

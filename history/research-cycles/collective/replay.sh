#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
mkdir -p results
python analyse.py
python fusion.py
python capacity.py
python figure.py
python verify.py

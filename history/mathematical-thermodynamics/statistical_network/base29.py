"""Shared paths. All outputs remain in the current study."""

import sys
from pathlib import Path
from functools import partial

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "entropy_transfer"
OUT = HERE / "results"
sys.path.insert(1, str(OLD))
import base28 as prior

R = prior.R
metrics = prior.metrics
save = partial(prior.save, folder=OUT)
read = partial(prior.read, folder=OUT)

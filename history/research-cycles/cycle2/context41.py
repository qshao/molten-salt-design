"""Frozen system definitions, augmented source checks and common evaluators."""

from pathlib import Path
import sys

HERE41 = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE41.parent / "cycle1"))
from context40 import (  # noqa: E402,F401
    DATA,
    MODEL,
    IDS,
    INPUT,
    MATH,
    PLAN,
    ROOT,
    OPS,
    R,
    read,
    save,
    scores,
    sp,
    records,
    states,
    drives,
    correction,
    base_H,
    envelope,
    upper,
    tangent,
    fmt,
)
from numerical_panel import tables, build, compare  # noqa: E402,F401
from rubidium36 import state_args, assessment, mixed  # noqa: E402,F401
from fullbound36 import ORDER, C1  # noqa: E402,F401
from compatible36 import matrices  # noqa: E402,F401
from orientation36 import center  # noqa: E402,F401
from enclose36 import V12  # noqa: E402,F401
from volume36 import shift  # noqa: E402,F401

OUT = HERE41 / "results"
OUT.mkdir(exist_ok=True)

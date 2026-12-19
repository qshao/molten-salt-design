"""Cycle 3 interface to the two frozen prior cycles. No inputs are changed."""

from pathlib import Path
import sys

HERE42 = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE42.parent / "cycle2"))
from context41 import (  # noqa: E402,F401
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
    tables,
    build,
    compare,
    ORDER,
    C1,
    V12,
    state_args,
    matrices,
    center,
    shift,
)
from surfaces import Model, variants, ALL, PARTS, decompose, select  # noqa: E402,F401
from face_exchange import series  # noqa: E402,F401

OUT = HERE42 / "results"
OUT.mkdir(exist_ok=True)
AUX = HERE42 / "inputs"
PREV = HERE42.parent / "cycle2" / "results"

"""Identify the fixed inputs and controls for the second research period."""

import sys
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "transfer"
sys.path.insert(0, str(ROOT.parent / "cycle7"))
import common as c
from lab import indices as indices, features as features, polar
from context42 import upper as upper, OPS as OPS, V12 as volume
from volume36 import params
import numpy as np

R, CORE, V12, KEYS = c.R, c.CORE, c.tr.BASE, c.tr.KEYS


@lru_cache(None)
def bridge(s, a):
    _, _, beta, A, p, T, _ = polar(s, a)
    B = 6 * p / (1 - (beta[:, None] + beta) / 2)
    norm = R * (T[:, None] + T) / 2
    strain = A / norm
    field = B / norm
    q = strain - field
    h = q[0, 1] + q[1, 2] - q[0, 2]
    w = params(volume, s, a)[1][0]
    return dict(
        ij=q[0, 1],
        jk=q[1, 2],
        ik=q[0, 2],
        j=h,
        elastic=strain[0, 1] + strain[1, 2] - strain[0, 2],
        polar=field[0, 1] + field[1, 2] - field[0, 2],
        w=w,
    )


if __name__ == "__main__":
    print(OPS)
    for s, a in KEYS:
        print(s, a, np.round(list(bridge(s, a).values()), 3))

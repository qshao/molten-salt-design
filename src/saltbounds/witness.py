"""Admissibility of explicit stable liquids and pairs that defeat a design."""

from fractions import Fraction as F
from .data import require
from .kernels import piecewise
from .thermo import J, drive


def check_liquid(curve, training, L, dx=0):
    """Validate all observations, including the competing solid on both sides."""
    shifts = curve.get("shift", {})
    require(
        all(abs(v) <= dx for v in shifts.values()),
        "composition shift exceeds allowance",
    )
    partial = piecewise(curve, L, -7)

    def branch(side, x, t):
        return drive(side, x, t) + J(partial(side, x))

    def maximum(x, t):
        return max(branch(s, x, t) for s in (0, 1))

    # These two end tests and global curvature/transfer signs establish one V.
    for side in (0, 1):
        require(
            branch(side, F(".582"), 600) > 0 and branch(side, F(side), 1100) < 0,
            "phase boundary outside working temperature range",
        )
    for key, (x, t) in training.items():
        actual = x + shifts.get(key, 0)
        require(
            maximum(actual, t - 2) > 0 and maximum(actual, t + 2) < 0,
            f"witness misses {key}",
        )
    return maximum


def pair(record, points, dx=0, L=24):
    target = record["name"]
    ids = set(record["train"])
    require(
        record["L"] == L
        and ids < points.keys()
        and target in points
        and target not in ids,
        "wrong witness set or ceiling",
    )
    require(len(record["sides"]) == 2, "expected two liquid examples")
    roots = []
    eps = F(1, 10000)
    for curve in record["sides"]:
        g = check_liquid(curve, {k: points[k] for k in ids}, L, dx)
        x = points[target][0] + curve.get("shift", {}).get(target, 0)
        t = curve["T"]
        require(
            600 < t - eps < t + eps < 1100 and g(x, t - eps) > 0 and g(x, t + eps) < 0,
            "wrong target root",
        )
        roots.append(t)
    separation = roots[1] - roots[0] - 2 * eps
    require(separation > 16, "no decisive separation")
    return frozenset(points.keys() - ids), separation

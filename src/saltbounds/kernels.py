"""Integrated curvature kernels and rational bounds on their absolute integrals."""

from fractions import Fraction as F
from .data import require
from .thermo import D
from functools import lru_cache


def scale(x, s):
    return -((x - s) ** 2) / 2


def kernel(t, x, s):
    return scale(max(x, t), 1) if s else min(F(), (t * t - x * x) / 2)


def area(a, b, left, mid, right, it=0):
    # Integral of the absolute value of a quadratic on [a,b]. The sign
    # of all its Bernstein coefficients suffices for exact integration.
    v = 2 * mid - (left + right) / 2
    if min(v, left, right) >= 0 or max(v, left, right) <= 0 or it >= 23:
        return (abs(left) + abs(v) + abs(right)) * (b - a) / 3
    h = (a + b) / 2
    return area(a, h, left, (2 * left + v + mid) / 4, mid, it + 1) + area(
        h, b, mid, (mid + v + 2 * right) / 4, right, it + 1
    )


def norm(data):
    # data entries are signed multipliers and rational feed positions.
    z = sum(m * scale(x, s) for m, x, s in data)
    require(z == 0, "failed z == 0")
    pieces = sorted({F(0), F(1)} | {x for m, x, s in data})

    def raw(t):
        return sum(m * kernel(t, x, s) for m, x, s in data)

    return sum(
        area(a, b, raw(a), raw((a + b) / 2), raw(b)) for a, b in zip(pieces, pieces[1:])
    )


def piecewise(tab, limit=D("15.753"), floor=-4):
    pts = list(map(D, tab["knots"]))
    v = list(map(D, tab["slopes"]))
    k = D(tab["start"])
    require(
        pts[0] == 0 and pts[-1] == 1 and (len(pts) == len(v) + 1),
        "failed pts[0] == 0 and pts[-1] == 1 and (len(pts) == len(v) + 1)",
    )
    lower = k
    cells = []
    for a, b, w in zip(pts, pts[1:], v):
        require(b > a, "failed b > a")
        cells.append((a, b, k, w))
        k += w * (b - a)
        lower = min(k, lower)
    require(max(map(abs, v)) < limit, "failed max(map(abs, v)) < limit")
    require(lower > floor, "failed lower > floor")

    @lru_cache(None)
    def evaluate(s, x):
        def seg(a, b, k, w):
            h = b - a
            return (s - a) * (k * h + w * h * h / 2) - (k * h * h / 2 + w * h**3 / 3)

        # A_s(x)= integral from s to x of (s-u) k(u) du.
        return sum(seg(a, min(x, b), k, w) for a, b, k, w in cells if a < x) - s * sum(
            seg(a, b, k, w) for a, b, k, w in cells
        )

    return evaluate

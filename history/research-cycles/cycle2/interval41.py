"""Interval Gibbs energies on the four benchmark faces and selected ternaries.

Energies relative to the pure liquids in J/mol salt. Inherit physical input
matrices as binary64 constants. Recompute Gibbs functions and directional
derivatives from scalar expressions, without composition finite differences.
"""

from functools import lru_cache
from itertools import combinations
from math import prod
import numpy as np
from mpmath import iv
from context41 import R, INPUT, read, state_args, matrices, C1, V12, OPS, drives
from volume36 import params
from surfaces import empirical, variants

iv.dps = 42
I = iv.mpf
E = iv.exp
L = iv.log
RR = I(float(R))


def lit(x):
    return I(str(x))


def val(x):
    return float(x.mid)


def dots(p, q):
    assert len(p) == len(q)
    return sum(a * b for a, b in zip(p, q))


def tangent(g, v, x, y):
    return g + sum((q - p) * z for p, q, z in zip(x, y, v))


def fmt(y):
    return "/".join("%.8g" % val(q) for q in y)


@lru_cache(None)
def fusion_coeffs():
    tables = read(INPUT / "fusion.csv") + read(INPUT / "rb_fusion.csv")
    return {b["salt"]: [lit(b[k]) for k in "abcef"] for b in tables}


def fusion(i, T):
    a, b, c, e, f = fusion_coeffs()[dict(L="Li", N="Na", K="K", R="Rb")[i] + "F"]
    return a + T * (b + c * T + e * L(T)) + f / T


def solid(u, T, collective):
    q = u * (1 - u)
    c = 16 * RR * (T - 1098) * L(I(3) / 2) if collective else 0
    g = RR * T * entropy(u) + q * (2500 + c * q)
    d = RR * T * L(u / (1 - u)) + (1 - 2 * u) * (2500 + 2 * c * q)
    return g, d


def entropy(u):
    return u * L(u) + (1 - u) * L(1 - u)


def mix_plane(x, y, T, collective):
    # Reference pure solids. x = solid assemblage composition, y = probe.
    w = x[1] / (1 - x[0])
    g, d = solid(w, T, collective)
    return (1 - y[0]) * g + (y[1] - w * (1 - y[0])) * d


@lru_cache(None)
def inputs(s):
    d, k, eta, w, terms, chi = state_args(s, "F", "S")
    C = matrices(C1, s, "F")
    assert eta == 1 / 6

    def ar(x):
        return [I(float(v)) for v in x]

    def mat(x):
        return [ar(y) for y in x]

    D = ar(d)
    K = ar(k)
    shifts = [(mat(m), mat(h), I(float(off))) for m, h, off in terms]
    return D, K, mat(w), shifts, mat(chi), mat(C)


def g_and_tangent(s, x, T, name, y=None):
    if y is None:
        y = x
    n = len(x)
    rt = RR * T
    assert len(y) == n == len(s)
    d, k, w, terms, chi, C = inputs(s)
    total = rt * sum(z * L(u) for u, z in zip(x, y))
    m = variants()[name]
    assert m.keep == () or name == "study38"
    assert name in ["study38", "SP"]
    for i, j in combinations(range(n), 2):
        a = x[i] * x[j]
        b = y[i] * x[j] + y[j] * x[i] - 2 * a
        if name == "SP":
            u = (1 + x[i] - x[j]) / 2
            du = ((y[i] - x[i]) - (y[j] - x[j])) / 2
            h, c = empirical(s[i] + s[j], "F")
            z = [I(float(hh)) - T * I(float(cc)) for hh, cc in zip(h, c)]
            term = (a + b) * (z[0] + u * (z[1] + u * z[2])) + a * du * (
                z[1] + 2 * u * z[2]
            )
        else:
            h = w[i][j] + rt * chi[i][j]
            for mul, en, off in terms:
                e = en[i][j]
                h += mul[i][j] * (
                    e / (1 + E(off)) - rt * L((1 + E(e / rt - off)) / (1 + E(-off)))
                )
            term = (a + b) * h
            c = C[i][j] * x[i] + C[j][i] * x[j]
            term += b * c + a * (C[i][j] * y[i] + C[j][i] * y[j])
        total += term
    if name == "study38":
        rad = sum(xi * ki * di for xi, ki, di in zip(x, k, d)) / dots(x, k)
        total += sum(yi * ki * (di - rad) ** 2 for yi, ki, di in zip(y, k, d)) / 12
        if n == 3:
            w = I(float(params(V12, s, "F")[1][0]))
            p = [1 - E(-12 * v) for v in x]
            Z = 1 + w * prod(p)
            dp = sum(
                (b - a) * 12 * E(-12 * a) * prod(p[j] for j in range(3) if i != j)
                for i, (a, b) in enumerate(zip(x, y))
            )
            total -= rt * (L(Z) + w * dp / Z) / 6
            symbol = OPS[s, "F"]
            if symbol == "q21":
                c = x[2] - x[1]
                dc = y[2] - y[1] - c
            else:
                assert symbol == "b5"
                c = L(I(6) / 5)
                dc = 0
            total += (
                6 * rt * prod(x) * (c * (sum(q / p for p, q in zip(x, y)) - 2) + dc)
            )
    return total


def excess_drive(s, x, t, m, y=None):
    if y is None:
        y = x
    return g_and_tangent(s, x, t, m, y) + sum(q * fusion(i, t) for i, q in zip(s, y))


def verify():
    rng = np.random.default_rng(425743)
    err = 0.0
    for s in ["LKR", "NKR", "NR", "LR", "LK", "KR", "NK"]:
        for name, m in variants().items():
            if name not in ("SP", "study38"):
                continue
            for _ in range(25):
                x, y = rng.dirichlet([0.7] * len(s), 2)
                t = rng.uniform(680, 1200)
                z = excess_drive(s, list(map(I, x)), I(t), name, list(map(I, y)))
                d = drives(s, "F", m(s, "F", x, t), t)
                err = max(err, abs(val(z) - y @ [d[i] for i in s]))
    print("350 independent tangent comparisons", err)
    assert err < 1.0e-7


if __name__ == "__main__":
    verify()

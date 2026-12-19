"""Equilibrium between Li-Na chloride liquid and Li-Na or Na-K solid solutions.

Composition order L,N,K, with inactive species removed. For the dual of the
all-solid problem, fix the Na potential and solve for the Li and K bounds.
"""

from functools import lru_cache
from math import log, log1p
import numpy as np
from scipy.optimize import brentq
from scipy.special import softmax
from context42 import R, Model, ALL, select, decompose, drives
from surfaces import term
from solids36 import solid_max
from conserved42 import catalog42


class Lu:
    """Replace the LN chloride face only by the assessed pair function."""

    def __init__(self, ref=Model()):
        self.ref = ref

    def state(self, s, a, x, t):
        if "L" not in s or "N" not in s or a != "Cl":
            return self.ref.state(s, a, x, t)
        i, j = s.index("L"), s.index("N")
        x = np.array(x)
        c = (1 + x[i] - x[j]) / 2
        r = 1 - c
        rt = R * t
        D = -1562 + 0.2 * t
        # v^2=(c-v)(r-v) exp(-D/RT)
        v = 2 * c * r / (1 + np.sqrt(1 + 4 * np.expm1(D / rt) * c * r))
        l, b = c - v, r - v
        g = 3 * (
            rt
            * (l * log(l / (c * c)) + b * log(b / (r * r)) + 2 * v * log(v / (c * r)))
            + v * D
        )
        h = 3 * v * (-1562)
        w = 3 * rt * log(l * r * r / (b * c * c))
        vv = rt * (2 / v + 1 / l + 1 / b)
        cc = 3 * (
            rt * (1 / l + 1 / b - 2 / c - 2 / r) - (rt * (1 / b - 1 / l)) ** 2 / vv
        )
        cp = 3 * 1562**2 / (t * vv)
        q = c * r
        f = g / q
        g1 = (w - (1 - 2 * c) * f) / q
        g2 = (cc + 2 * f - 2 * (1 - 2 * c) * g1) / q
        block = term(x, i, j, (f, g1, g2), h / q, cp / q)
        if len(s) == 2:
            return block
        parts = decompose(s, a, x, t)
        parts[0]["LN", "Cl"] = block
        return select(x, parts, self.ref.swap, self.ref.keep)

    def __call__(self, s, a, x, t):
        return self.state(s, a, x, t).mu(x) + R * t * np.log(x)


MODELS = {
    "38": Model(),
    "SP": Model(ALL, ()),
    "Lu": Lu(),
    "Pair": Model(keep=()),
    "LuPair": Lu(Model(keep=())),
    "LuSP": Lu(Model(ALL, ())),
    "conserved": catalog42()["P12_bal_rep"],
    "fixed6": catalog42()["F6_bal_rep"],
    **{"swap" + k: Model(frozenset([(k, "Cl")])) for k in ("LN", "NK", "LK")},
}


@lru_cache(None)
def pure(s, t):
    d = drives(s, "Cl", np.zeros(len(s)), t)
    return np.array([d[k] for k in s])


def coeff(host, t, solid):
    if host == "L":
        return (12100.0, -9200.0) if solid == "Lu" else (9800.0, -5200.0)
    return (14333 + t * (32.796 - 5.593 * log(t)), 3278.0)


def pair(y, t, A, B):
    """Component potentials relative to the pure solids in host,Na order."""
    return (
        R * t * log1p(-y) + y * y * (A - B + 2 * B * y),
        R * t * log(y) + (1 - y) ** 2 * (A + 2 * B * y),
    )


def checks(s, t, mu, solid):
    d = mu + pure(s, t)
    if s == "LK":
        return {k: (d[i], np.eye(2)[i]) for i, k in enumerate(s)}
    n = s.index("N")
    vals = {}
    for i, k in enumerate(s):
        if k == "N":
            continue
        A, B = coeff(k, t, solid)
        v, y = solid_max(d[i], d[n], t, A, B)
        lab = "LN" if k == "L" else "NK"
        vals[lab] = (v, np.eye(len(s))[i] * (1 - y) + np.eye(len(s))[n] * y)
    return vals


def upper42(name, solid, s, x):
    law = MODELS[name]

    def obs(t):
        q = checks(s, t, law(s, "Cl", x, t), solid)
        return max([(v, k, y) for k, (v, y) in q.items()], key=lambda v: v[0])

    t = brentq(lambda t: obs(t)[0], 450.0, 1300.0, xtol=1e-9)
    v, k, y = obs(t)
    assert abs(v) < 1e-5
    return t, k, y


@lru_cache(None)
def intervals(k, t, solid):
    a, b = coeff(k, t, solid)

    def h(y):
        return R * t / (y * (1 - y)) + 2 * (b - a) - 6 * b * y

    q = brentq(
        lambda y: R * t * (2 * y - 1) / (y * (1 - y)) ** 2 - 6 * b, 1.0e-12, 1 - 1.0e-12
    )
    if h(q) >= 0:
        return [(1e-14, 1 - 1e-14)]
    return [(1e-14, brentq(h, 1.0e-14, q)), (brentq(h, q, 1 - 1e-14), 1 - 1e-14)]


def branch(k, t, solid, dn):
    a, b = coeff(k, t, solid)
    roots = []
    for lo, hi in intervals(k, t, solid):
        f = lambda y: pair(y, t, a, b)[1] - dn
        if f(lo) <= 0 <= f(hi):
            y = brentq(f, lo, hi, xtol=1e-15)
            roots.append((pair(y, t, a, b)[0], y))
    if not roots:
        raise ValueError((k, t, dn))
    return sorted(roots)


def wide(k, t, solid):
    """Coexisting Na fractions if this solid has a miscibility gap."""
    seg = intervals(k, t, solid)
    if len(seg) < 2:
        return None
    a, b = coeff(k, t, solid)
    lo = pair(seg[1][0], t, a, b)[1]
    hi = pair(seg[0][1], t, a, b)[1]

    def f(d):
        v = sorted(branch(k, t, solid, d), key=lambda q: q[1])
        assert len(v) == 2
        return v[0][0] - v[1][0]

    dn = brentq(f, lo, min(hi, -1e-6), xtol=1e-10)
    return dn, sorted(branch(k, t, solid, dn))


@lru_cache(maxsize=20000)
def dry(s, xt, t, solid):
    x = np.array(xt)
    if s == "LK":
        return -pure(s, t), np.zeros(2), 0
    n = s.index("N")

    def phases(d):
        return [(i, branch(k, t, solid, d)) for i, k in enumerate(s) if k != "N"]

    # Na consumed is increasing, with jumps at two-solid tangencies.
    def delta(d):
        return sum(x[i] * u[0][1] / (1 - u[0][1]) for i, u in phases(d)) - x[n]

    low = -15 * R * t
    dn = brentq(delta, low, -1e-4, xtol=1e-9)
    m = np.full(len(x), dn)
    occ = np.zeros(len(x))
    jumps = 0
    for i, opts in phases(dn):
        m[i] = opts[0][0]
        occ[i] = opts[0][1]
        if len(opts) > 1 and opts[1][0] - opts[0][0] < 1e-6:
            jumps += 1
            occ[i] = -1
    if jumps == 0:
        assert abs(delta(dn)) < 1.0e-6, (s, x, t, solid, dn, delta(dn))
    mu = m - pure(s, t)
    assert max(abs(v) for v, y in checks(s, t, mu, solid).values()) < 1.0e-5
    return mu, occ, jumps


def dissolve(s, t, mu, law, start=None):
    """Minimum distance of liquid to a test plane, via tangent Newton step."""
    rt = R * t
    n = len(s)
    x = softmax(mu / rt) if start is None else np.asarray(start)
    B = np.eye(n)[:, :-1] - np.eye(n)[:, [-1]]
    for j in range(30):
        g = law.state(s, "Cl", x, t)
        v = g.mu(x) + rt * np.log(x) - mu
        r = B.T @ v
        if np.max(abs(r)) < 2.0e-7:
            return x @ v, x
        H = B.T @ (g.h + np.diag(rt / x)) @ B
        assert np.linalg.eigvalsh(H).min() > 0
        d = B @ np.linalg.solve(H, r)
        step = min(1.0, 0.8 / np.max(d / x))
        x = x - step * d
        x /= x.sum()
    raise ArithmeticError((s, t, x, mu, r))


@lru_cache(maxsize=20000)
def onset42(name, solid, s, xt):
    law = MODELS[name]

    def obs(t):
        mu, occ, j = dry(s, xt, t, solid)
        return dissolve(s, t, mu, law)

    t = brentq(lambda t: obs(t)[0], 530.0, 1200.0, xtol=1e-8)
    e, b = obs(t)
    assert abs(e) < 1.0e-5
    return t, b


def get(name, solid, s, x):
    t, k, y = upper42(name, solid, s, x)
    h, b = onset42(name, solid, s, tuple(x))
    assert h <= t + 1e-6
    return t, k, y, h, b


if __name__ == "__main__":
    for k in ["L", "K"]:
        for sol in ["base", "Lu"]:
            print(k, sol, wide(k, 625, sol))
    for name in ["38", "SP", "Lu"]:
        for sol in ["base", "Lu"]:
            for n in [0.05, 0.09, 0.126, 0.15, 0.19]:
                x = np.array([0.592 * (1 - n), n, 0.408 * (1 - n)])
                t, k, y, h, b = get(name, sol, "LNK", x)
                print(
                    name,
                    sol,
                    n,
                    round(h, 2),
                    round(t, 2),
                    k,
                    round(y[1], 4),
                    np.round(b, 4),
                )

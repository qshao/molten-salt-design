"""Independent interval replay of dual witnesses without an optimizer.

Uses the scalar Gibbs function with second-order directional jets, plus
rational polynomial expansion. The shared inputs are frozen numbers only.
"""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import groupby, product
from math import comb
from mpmath import iv

from context40 import OUT, R, read, save
from rubidium36 import state_args
from volume36 import params
from enclose36 import V12
from fullbound36 import C1
from compatible36 import matrices
from solids36 import standard

iv.dps = 48
A = (Q(24, 100), Q(21, 100), Q(55, 100))
B = (Q(233, 921), Q(131408, 636411), Q(344000, 636411))
U = Q(4306, 5)
T = Q(191285, 204)
K = "NKC"
LIQ = "F"
CUT = {"NK": (0, 1, 24770, Q(1, 20)), "KC": (1, 2, 10448, Q(1, 4))}


def unit(i):
    return tuple(Q(i == j) for j in range(3))


def num(v):
    if isinstance(v, Q):
        return iv.mpf(v.numerator) / v.denominator
    if isinstance(v, int):
        return iv.mpf(v)
    return iv.mpf(float(v))


def vec(text):
    return tuple(map(Q, text.split("|")))


class Jet:
    def __init__(self, x, d=0, h=0):
        self.x, self.d, self.h = x, d, h

    def __add__(self, z):
        if not isinstance(z, Jet):
            z = Jet(z)
        return Jet(self.x + z.x, self.d + z.d, self.h + z.h)

    __radd__ = __add__

    def __mul__(self, z):
        if not isinstance(z, Jet):
            z = Jet(z)
        return Jet(
            self.x * z.x,
            self.d * z.x + self.x * z.d,
            self.h * z.x + 2 * self.d * z.d + self.x * z.h,
        )

    __rmul__ = __mul__

    def inv(self):
        b = 1 / self.x
        return Jet(b, -self.d * b * b, 2 * self.d * self.d * b * b * b - self.h * b * b)

    def log(self):
        a = self.d / self.x
        return Jet(iv.ln(self.x), a, self.h / self.x - a * a)

    def exp(self):
        a = iv.exp(self.x)
        return Jet(a, a * self.d, a * (self.h + self.d * self.d))


D, k, eta, W, parts, chi = state_args(K, LIQ, "S")
C = matrices(C1, K, LIQ)
assert C1.n == 1 and eta == 1 / 6 and V12.n == 12 and V12.share == 6
V = num(params(V12, K, LIQ)[1][0])


@lru_cache(None)
def thermal(t):
    rt = num(R) * num(t)
    w = {}
    for i, j in product(range(3), repeat=2):
        z = num(W[i, j]) + rt * num(chi[i, j])
        for m, E, c in parts:
            a = num(E[i, j]) / rt
            b = iv.exp(-num(c))
            z += (
                num(m[i, j])
                * rt
                * (a * b / (1 + b) - iv.ln((1 + b * iv.exp(a)) / (1 + b)))
            )
        w[i, j] = z
    return w


@lru_cache(None)
def direction(x, d, t, curve):
    # Scalar Gibbs energy, with directions v for curvature and y-x for mu.
    assert sum(d) == (0 if curve else 1) and sum(x) == 1 and min(x) > 0
    y = [Jet(num(v), num(u if curve else u - v)) for v, u in zip(x, d)]
    rt = num(t) * num(R)
    g = sum(z * z.log() for z in y) * rt
    w = thermal(t)
    for i, j in product(range(3), repeat=2):
        g += y[i] * y[j] * (w[i, j] / 2) + y[i] * y[i] * y[j] * num(C[i, j])
    q = sum(y[i] * num(k[i]) for i in range(3))
    b = sum(y[i] * (num(k[i]) * num(D[i])) for i in range(3))
    h = sum(y[i] * (num(k[i]) * num(D[i]) ** 2) for i in range(3))
    g += (h + b * b * q.inv() * (-1)) * num(Q(1, 12))
    a = Jet(V)
    for z in y:
        a *= (z * (-12)).exp() * (-1) + 1
    g += (a + 1).log() * (-rt / 6)
    g += y[0] * y[1] * y[2] * (6 * rt * iv.ln(num(Q(6, 5))))
    return -g.h if curve else g.x + g.d


@lru_cache(None)
def fusion(t):
    v = num(t)
    out = []
    for a in K:
        _, h, b, c, e, f = map(num, standard(a, LIQ).ravel())
        out.append(h + b * v + c * v * v + e * v * iv.ln(v) + f / v)
    return out


def ideal(x):
    return num(x) * iv.ln(num(x)) if x else num(0)


@lru_cache(None)
def drive(x, y, t, phase):
    v = direction(x, y, t, False) + sum(num(p) * f for p, f in zip(y, fusion(t)))
    if phase in CUT:
        i, j, p, c = CUT[phase]
        assert 0 <= y[i] <= c and y[j] == 1 - y[i]
        v -= num(y[i]) * p + num(R) * num(t) * (ideal(y[i]) + ideal(y[j]))
    else:
        assert y == unit(K.index(phase))
    return v


@lru_cache(None)
def monomials(n, x, u, is_curve):
    d = u if is_curve else tuple(i - j for i, j in zip(u, x))
    out = []
    for i in range(1, n - 1):
        for j in range(1, n - i):
            p = [Q(1), Q(0), Q(0)]
            for a, b, e in zip(x, d, [i, j, n - i - j]):
                c = [a ** (e - k) * b**k * comb(e, k) for k in range(min(e, 2) + 1)]
                p = [
                    sum(p[deg - k] * v for k, v in enumerate(c) if k <= deg)
                    for deg in range(3)
                ]
            out.append(-2 * p[2] if is_curve else p[0] + p[1])
    return out


def bound(key, group):
    test, phase, y = key
    n = int(group[0]["degree"])
    b = int(group[0]["size"])
    method = group[0]["thermal"]
    coeff = [Q(0)] * comb(n - 1, 2)
    assert group[0]["kind"] == "target" and 3 <= n <= 6
    gap = num(0)
    for i, r in enumerate(group):
        kind = r["kind"]
        x, u = vec(r["composition"]), vec(r["direction"])
        w = Q(r["weight"])
        cols = monomials(n, x, u, kind == "curve")
        assert len(cols) == len(coeff)
        coeff = [v + w * f for v, f in zip(coeff, cols)]
        if not i:
            assert w == -1 and u == vec(y) and x == B and r["label"] == "751_" + phase
            val = drive(x, u, T, phase)
        else:
            assert w >= 0
            if kind == "curve":
                val = direction(x, u, T, True)
            else:
                assert kind == "upper" and x == A and r["label"].startswith("15_")
                p = r["label"].split("_")[1]
                val = drive(A, u, T, p)
                if r["label"].endswith("_early"):
                    if method == "secant":
                        val += num(T - U) * b
                    elif method == "enthalpy":
                        val = drive(A, u, U, p)
                    else:
                        assert method in ("entropy", "gh") and (
                            method == "gh" or b == 0
                        )
                        val = drive(A, u, U, p) * num(T / U) - b * num(T / U - 1)
            assert abs(val - num(r["constant_Jmol"])) < num("1e-6")
        gap -= num(w) * val
    assert (
        not any(coeff)
        and gap < 0
        and abs(gap - num(group[0]["drive_bound_Jmol"])) < num("1e-7")
    )
    return gap


def continuous(ends, phase):
    if phase in tuple(K):
        assert list(ends) == [unit(K.index(phase))]
        return next(iter(ends.values()))
    i, j, p, c = CUT[phase]
    a = ends[unit(j)]
    b = ends[tuple(c * x + (1 - c) * y for x, y in zip(unit(i), unit(j)))]
    rt = num(T) * num(R)
    # Line interpolating the two bounds after adding back the convex
    # solid entropy. Supremum of that line minus RT times binary entropy.
    slope = (b - a + rt * (ideal(c) + ideal(1 - c))) / (rt * num(c))
    if slope > iv.ln(num(c / (1 - c))):
        return b
    return a + rt * iv.ln(1 + iv.exp(slope))


def verify():
    rows = read(OUT / "branch_support.csv")
    by = {}
    for key, g in groupby(rows, lambda r: (r["test"], r["phase"], r["endpoint"])):
        test, k, y = key
        z = by.setdefault(test, {}).setdefault(k, {})
        assert vec(y) not in z
        z[vec(y)] = bound(key, list(g))
    out = []
    for test, phases in by.items():
        assert set(phases) == set(K) | set(CUT)
        limits = {k: continuous(v, k) for k, v in phases.items()}
        assert all(g < -num("0.001") for g in limits.values())
        caps = {k: float(g.b) for k, g in limits.items()}
        out.append(
            dict(
                test=test,
                **caps,
                max_drive_Jmol=max(caps.values()),
                largest_interval_Jmol=max(float(v.delta) for v in limits.values()),
            )
        )
    ids = {
        r["test"]
        for r in read(OUT / "branch_limits.csv")
        if int(r["excluded"]) and int(r["degree"]) <= 6
    }
    assert ids == set(by)
    print(
        "independent interval checks",
        save(OUT / "branch_verified.csv", out),
        max(x["max_drive_Jmol"] for x in out),
    )


if __name__ == "__main__":
    verify()

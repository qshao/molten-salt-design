"""NaCl-RbCl salt-pair statistical models and terminal solids, SI units."""

import numpy as np
from math import log
from functools import lru_cache
from scipy.optimize import brentq, root
from context42 import R, Model, decompose, select, drives
from surfaces import term, sp_term
from solids36 import solid_max


def mq(c, t, z):
    """NaCl fraction c, v = X_NaRb/2. Equal-degree MQ, molar excess."""
    r = 1 - c
    rt = R * t
    h0, h1, h2 = -1137.35, -34.22, 55.08
    A, B, C = h0 + 1.11 * t, h1 - 0.75 * t, h2 + 0.42 * t

    def station(v):
        return (
            rt * log(v * v / ((c - v) * (r - v))) + A + B * c + C * r - 2 * v * (B + C)
        )

    e = min(c, r)
    # Strictly positive second derivative for 400..1550 K.
    assert B + C < 0
    v = brentq(station, e * 1e-12, e * (1 - 1e-14), xtol=1e-20)
    a, b = c - v, r - v
    h = v * (h0 + h1 * a + h2 * b)
    d = a * log(a / (c * c)) + b * log(b / (r * r)) + 2 * v * log(v / (r * c))
    g = rt * d + v * (A + B * a + C * b)
    w = rt * log(a * r * r / (b * c * c)) + v * (B - C)
    vv = rt * (2 / v + 1 / a + 1 / b) - 2 * (B + C)
    cv = rt * (1 / b - 1 / a) + B - C
    cc = rt * (1 / a + 1 / b - 2 / c - 2 / r) - cv**2 / vv
    cp = (h0 + h1 * c + h2 * r - 2 * v * (h1 + h2)) ** 2 / (t * vv)
    return np.array([g, w, cc, h, cp]) * (z / 2)


@lru_cache(None)
def penalty(c, k, which, conserve):
    """G/RT and first two x_Na derivatives for loss of oriented triplets."""
    r = 1 - c
    a = (k / 2) if which in "RA" else 0.0
    b = (k / 2) if which in "NA" else 0.0

    # P = 1 - p(1-p) [a(1-p)+bp].
    def prop(p):
        u = p * (1 - p)
        w = a + (b - a) * p
        f = 1 - u * w
        fp = -(1 - 2 * p) * w - u * (b - a)
        fpp = 2 * w - 2 * (1 - 2 * p) * (b - a)
        return f, fp / f, fpp / f - (fp / f) ** 2

    if not conserve:
        f, d, h = prop(c)
        return -np.array([log(f), d, h]) / 3
    p = brentq(lambda p: p + p * (1 - p) * prop(p)[1] / 3 - c, 0.0, 1.0, xtol=1e-18)
    f, d, h = prop(p)
    u = p * (1 - p)
    # mean c per site, derivative with respect to log odds = variance/3
    var = u * (1 + ((1 - 2 * p) * d + u * h) / 3)
    assert var > 0
    g = -c * log(c / p) - r * log(r / (1 - p)) - log(f) / 3
    w = log(p * r / (c * (1 - p)))
    return np.array([g, w, 1 / var - 1 / (c * r)])


def proposed(name, c, t):
    if name.startswith("MQ"):
        return mq(c, t, int(name[2:]))
    if name == "ideal":
        return np.zeros(5)
    q = c * (1 - c)
    a = -3222 - 335 * c
    h = q * a
    hv = np.array([h, (1 - 2 * c) * a - 335 * q, -2 * a - 670 * (1 - 2 * c), h, 0.0])
    if name != "H":
        which, k, mode = name
        hv[:3] += R * t * penalty(c, int(k), which, mode == "b")
    return hv


def ratio(data, c):
    q = c * (1 - c)
    g, d, h, H, C = data
    v = g / q
    u = (d - (1 - 2 * c) * v) / q
    w = (h + 2 * v - 2 * (1 - 2 * c) * u) / q
    return (v, u, w), H / q, C / q


class Chloride:
    def __init__(self, name):
        self.name = name

    def state(self, s, a, x, t):
        x = np.array(x)
        if "N" not in s or "R" not in s or a != "Cl" or self.name == "38":
            return Model().state(s, a, x, t)
        i, j = s.index("N"), s.index("R")
        c = (1 + x[i] - x[j]) / 2
        if self.name == "SP":
            part = sp_term(x, i, j, c, "NR", "Cl", t)
        else:
            part = term(x, i, j, *ratio(proposed(self.name, c, t), c))
        if len(s) == 2:
            return part
        allterms = decompose(s, a, x, t)
        allterms[0]["NR", "Cl"] = part
        return select(x, allterms)

    def __call__(self, s, a, x, t):
        return self.state(s, a, x, t).mu(x) + R * t * np.log(x)


CHOICES = [w + str(k) + b for w in "RNA" for k in (1, 2, 3) for b in "bf"]
NAMES = ["38", "SP", "MQ4", "MQ6", "MQ12", "ideal", "H", *CHOICES]


@lru_cache(None)
def table2(t, sign=1):
    """Independent sensitivity only, Table 2 for T below 1500 K."""
    t0 = 298.15
    assert 298.15 < t <= 1500

    def g(h, s, c, d):
        return h - t * s + c * (t - t0 - t * log(t / t0)) - d * (t - t0) ** 2 / 2

    return np.array(
        [
            g(-394956, 76.0761, 77.7638, sign * 0.0075312)
            - g(-411119.8, 72.1322, 45.9403, 0.0163176),
            g(-418498.2, 98.2792, 64.0152, 0)
            - g(-430533.6, 91.6296, 48.116, 0.0104182),
        ]
    )


@lru_cache(None)
def archived(t):
    q = drives("NR", "Cl", np.zeros(2), t)
    return np.array([q["N"], q["R"]])


def crystals(d, t, solid):
    dn, dr = d
    if solid == "pure":
        return np.array([dn, dr]), np.zeros(2)
    if solid in ("current", "relax"):
        alpha = solid_max(dn, dr - 31027, t, 0, 0, 0.02 if solid == "current" else 0.40)
        beta = solid_max(dr, dn - 18325, t, 0, 0, 0.07 if solid == "current" else 0.40)
    elif solid in ("Kang", "Kcap"):
        alpha = solid_max(dn, dr - 31078.51, t, 0, 0, 0.02 if solid == "Kcap" else 0.40)
        beta = solid_max(
            dr, dn, t, 11602.78, 90734.39, 0.07 if solid == "Kcap" else 0.40
        )
    else:
        raise ValueError(solid)
    return np.array([alpha[0], beta[0]]), np.array([alpha[1], beta[1]])


def calc(name, r, t, solid="current", std="orig"):
    mu = Chloride(name)("NR", "Cl", np.array([1 - r, r]), t)
    d = mu + (archived(t) if std == "orig" else table2(t, 1 if std == "table" else -1))
    return crystals(d, t, solid)


@lru_cache(None)
def liquidus(name, r, solid="current", std="orig"):
    f = lambda t: calc(name, r, t, solid, std)[0].max()
    t = brentq(f, 450, 1400, xtol=1e-10)
    d, y = calc(name, r, t, solid, std)
    j = d.argmax()
    assert abs(d[j]) < 1e-6
    return t, "ab"[j], y[j], d[1 - j]


@lru_cache(None)
def invariant(name, solid="current", std="orig"):
    f = lambda v: calc(name, *v, solid, std)[0]
    sol = root(f, [0.56, 823.15], tol=1e-11)
    r, t = sol.x
    d, y = calc(name, r, t, solid, std)
    assert max(abs(d)) < 1e-5 and y[0] < r < 1 - y[1]
    return r, t, *y


def coexist(t, solid):
    # Common tangent between terminal solids. Returns activities w.r.t. pure solids.
    res = root(lambda v: crystals(v, t, solid)[0], [0, 0], tol=1e-11)
    v, y = crystals(res.x, t, solid)
    assert max(abs(v)) < 1e-5
    return res.x, y


if __name__ == "__main__":
    for std in ["orig", "table", "minus"]:
        for j in [0, 1]:
            print(
                std,
                j,
                brentq(
                    lambda t: (
                        archived(t)
                        if std == "orig"
                        else table2(t, 1 if std == "table" else -1)
                    )[j],
                    900,
                    1200,
                ),
            )
        for k in ["38", "SP", "MQ4", "MQ6", "MQ12"]:
            print(k, std, np.round(invariant(k, "Kang", std), 5))
    for s in ["current", "Kang", "Kcap", "relax"]:
        print(s, coexist(788.15, s))

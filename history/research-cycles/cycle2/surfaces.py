"""Pair contributions, their symmetric extensions and multicomponent residuals.

All outputs in J/mol salt, K. A term is the first and second composition
derivatives of the unprojected scalar Gibbs energy. Projection to chemical
potentials takes place once. Caloric derivatives are for the same function.
"""

from dataclasses import dataclass
from itertools import combinations
from functools import lru_cache
import numpy as np
from context41 import (
    ORDER,
    R,
    state_args,
    matrices,
    C1,
    shift,
    V12,
    correction,
    OPS,
    center,
)
from rubidium36 import SP, SP_R

PAIRS = tuple(
    ("".join(pair), a) for a in ("F", "Cl") for pair in combinations(ORDER, 2)
)
PARTS = ("radial", "block", "overlap", "symbol")
ALL = frozenset(PAIRS)


@dataclass
class Derivative:
    g: float
    v: np.ndarray
    h: np.ndarray
    enthalpy: float
    cp: float

    def __add__(self, y):
        return Derivative(
            self.g + y.g,
            self.v + y.v,
            self.h + y.h,
            self.enthalpy + y.enthalpy,
            self.cp + y.cp,
        )

    def __mul__(self, y):
        return Derivative(
            self.g * y, self.v * y, self.h * y, self.enthalpy * y, self.cp * y
        )

    def __sub__(self, y):
        return self + y * (-1.0)

    def mu(self, x):
        return self.v + (self.g - x @ self.v)


def zero(n):
    return Derivative(0.0, np.zeros(n), np.zeros((n, n)), 0.0, 0.0)


@lru_cache(None)
def empirical(s, a):
    if (s, a) in SP_R:
        r = SP_R[s, a]
        h0, h1, h2, s0, s1, s2 = [
            float(r[k]) for k in ["h0", "h1", "h2", "s0", "s1", "s2"]
        ]
        forward = False
    else:
        r = SP[s, a]
        h0, h1, h2, b, s0, s1 = [
            float(r[k]) for k in ["h0", "h1", "h2", "h12", "s0", "s1"]
        ]
        h1 += b
        h2 -= b
        s2 = 0.0
        forward = s[0] == r["x"]
    if not forward:
        h0, h1 = h0 + h1 + h2, -h1 - 2 * h2
        s0, s1 = s0 + s1 + s2, -s1 - 2 * s2
    return (h0, h1, h2), (s0, s1, s2)


def poly(coeff, u):
    a, b, c = coeff
    return a + u * (b + c * u), b + 2 * c * u, 2 * c


def term(x, i, j, values, H=None, cp=0.0):
    value, first, second = values
    q = x[i] * x[j]
    v = np.zeros(len(x))
    h = np.zeros((len(x), len(x)))
    v[i] = x[j] * value + q * first / 2
    v[j] = x[i] * value - q * first / 2
    h[i, i] = x[j] * first + q * second / 4
    h[j, j] = -x[i] * first + q * second / 4
    h[i, j] = h[j, i] = value + (x[i] - x[j]) * first / 2 - q * second / 4
    return Derivative(q * value, v, h, q * (value if H is None else H), cp * q)


def sp_term(x, i, j, u, s, a, t):
    p, z = empirical(s, a)
    hv = poly(p, u)
    sv = poly(z, u)
    return term(x, i, j, [a1 - t * b1 for a1, b1 in zip(hv, sv)], hv[0])


def add_radial(x, k, d, eta):
    q = x @ k
    dv = d - (x @ (k * d)) / q
    v = 0.5 * eta * k * dv**2
    g = x @ v
    return Derivative(g, v, -eta * np.outer(k * dv, k * dv) / q, g, 0.0)


def add_block(x, C):
    g = (x * x) @ (C @ x)
    v = 2 * x * (C @ x) + (x * x) @ C
    h = 2 * x[:, None] * C
    return Derivative(g, v, h + h.T + np.diag(2 * C @ x), g, 0.0)


def interaction(s, a, t):
    d, k, eta, w, args, chi = state_args(s, a, "S")
    g, h, c = map(sum, zip(*[center(t, *p) for p in args]))
    return d, k, eta, w + g + R * t * chi, w + h, c


@lru_cache(None)
def local_pairs(s, a):
    return tuple((i, j, (s[i] + s[j], a)) for i, j in combinations(range(len(s)), 2))


def decompose(s, a, x, t, ops=OPS):
    x = np.asarray(x)
    n = len(x)
    d, k, eta, w, h, cp = interaction(s, a, t)
    C = matrices(C1, s, a)
    rp = zero(n)
    bp = zero(n)
    pairs = {}
    spairs = {}
    for i, j, key in local_pairs(s, a):
        u = (1 + x[i] - x[j]) / 2
        v = k[j] + (k[i] - k[j]) * u
        z = (k[i] - k[j]) / v
        y = 0.5 * eta * k[i] * k[j] * (d[i] - d[j]) ** 2 / v
        r = term(x, i, j, (y, -z * y, 2 * z * z * y))
        c = C[i, j] - C[j, i]
        b = term(x, i, j, (C[j, i] + c * u, c, 0.0))
        rp = rp + r
        bp = bp + b
        pairs[key] = term(x, i, j, (w[i, j], 0.0, 0.0), h[i, j], cp[i, j]) + r + b
        spairs[key] = sp_term(x, i, j, u, *key, t)
    out = {"radial": add_radial(x, k, d, eta) - rp, "block": add_block(x, C) - bp}
    for tag, (mu, g, H) in [
        ("overlap", shift(V12, s, a, x)),
        ("symbol", correction(s, a, x, ops)),
    ]:
        # mu itself is a valid gradient representative on tangent directions.
        out[tag] = Derivative(g, mu, H, 0.0, 0.0) * (R * t)
    return pairs, spairs, out


def select(x, parts, swap=frozenset(), keep=PARTS):
    p, q, res = parts
    ans = zero(len(x))
    for key, value in p.items():
        ans = ans + (q[key] if key in swap else value)
    for term_name in keep:
        ans = ans + res[term_name]
    return ans


@dataclass(frozen=True)
class Model:
    swap: frozenset = frozenset()
    keep: tuple = PARTS

    def state(self, s, a, x, t):
        return select(x, decompose(s, a, x, t), self.swap, self.keep)

    def __call__(self, s, a, x, t):
        return self.state(s, a, x, t).mu(x) + R * t * np.log(x)


def variants():
    models = {
        "study38": Model(),
        "SP": Model(ALL, ()),
        "pair38": Model(keep=()),
        "SPplus": Model(ALL),
    }
    for key in PAIRS:
        models["replace_" + "-".join(key)] = Model(frozenset([key]))
    for part in PARTS:
        models["drop_" + part] = Model(keep=tuple(k for k in PARTS if k != part))
        models["only_" + part] = Model(keep=(part,))
    return models

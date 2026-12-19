"""Frozen Redlich-Kister/Muggianu and common-coordination MQM pair controls."""

from dataclasses import dataclass, replace
import numpy as np
from base29 import R
from nodes29 import stability
from pathscores import MAIN
from fields28 import outer, sym

# P0,P1,P2 of x_second-x_first. Direct SP equations take precedence over rounded A2.
COEF = {
    "LN": ((-7381, 184, 0), (-2.169, -0.562, 0)),
    "LK": (
        (-19251 - 1205 / 2 + 4732 / 3, -1205 / 2 + 4732 / 2, 4732 / 6),
        (-2.948, 1.573, 0),
    ),
    "NK": ((-355, 0, 0), (-2.541, 0, 0)),
    "LC": ((-11050 - 7450 / 2 - 5525 / 6, 3725, 5525 / 6), (0, 0, 0)),
    "NC": ((2314, -1359, 0), (0, 0, 0)),
    "KC": ((2028, 0, 0), (0, 0, 0)),
}
Z = 6


@dataclass(frozen=True)
class Reference:
    name: str

    def crust(self, sys, method="kohler"):
        c = MAIN.crust(sys)
        return replace(c, model=Model(c.model, self.name))


@dataclass(frozen=True)
class Model:
    parent: object
    name: str

    def __getattr__(self, k):
        return getattr(self.parent, k)

    @property
    def count(self):
        if self.name == "SP":
            return sum(np.count_nonzero(COEF[k]) for k in self.edges)
        return sum(1 + int(k in ("LN", "LK", "NK")) for k in self.edges)

    def pairs(self):
        for k in self.edges:
            i, j = map(self.sys.index, k)
            a = np.array(COEF[k])
            yield i, j, a[:, 0] - 0.5 * a[:, 2], a

    def build(self, x, second=False):
        return (Pair if self.name in ("MQ", "D9") else Polynomial)(
            self, np.asarray(x, float), second
        )


class Polynomial:
    def __init__(self, m, x, second):
        self.x = x
        I = np.eye(len(m.ids))
        self.v, self.dv, self.ddv = 0.0, 0.0, 0.0
        for i, j, mid, a in m.pairs():
            d = I[j] - I[i]
            l = x[..., i]
            r = x[..., j]
            w = l * r
            dw = l[..., None] * I[j] + r[..., None] * I[i]
            z = r - l
            b, c = a[:, 1:].T if m.name == "SP" else np.zeros((2, 2))
            mul = lambda s, y: np.multiply.outer(s, y)
            u = mul(mid, np.ones_like(z)) + mul(b, z) + 1.5 * mul(c, z * z)
            v = mul(b, np.ones_like(z)) + 3 * mul(c, z)
            self.v += w * u
            self.dv += dw * u[..., None] + (w * v)[..., None] * d
            if second:
                self.ddv += (
                    u[..., None, None] * sym(I[i], I[j])
                    + v[..., None, None] * sym(dw, d)
                    + 3 * mul(c, w)[..., None, None] * outer(d, d)
                )

    def prop(self, hs, t):
        h, s = hs
        g = h - t * s
        return np.stack([g, h + 0.0 * g, 0.0 * g])

    def bulk(self, t):
        return self.prop(self.v, np.asarray(t))

    def partials(self, t):
        hs = self.v[..., None] + self.dv - (self.dv * self.x).sum(-1, keepdims=True)
        return self.prop(hs, np.asarray(t)[..., None])

    def hessian(self, t):
        return self.ddv[0] - np.asarray(t)[..., None, None] * self.ddv[1]

    def curvature(self, t):
        return stability(self.x, self.hessian(t), t)


class Pair:
    def __init__(self, m, x, second):
        self.x = x
        n = len(m.ids)
        self.I = np.eye(n)
        self.E, self.S = np.zeros((2, n, n))
        for i, j, mid, _ in m.pairs():
            if m.name == "D9":
                assert m.sys == "KC"
                mid = np.array([1950.0, -0.9])
            self.E[i, j] = self.E[j, i] = mid[0] / Z
            self.S[i, j] = self.S[j, i] = mid[1] / Z
        self.last = None

    def solve(self, t):
        t = np.asarray(t)
        if self.last is not None and np.array_equal(self.last[0], t):
            return self.last[1:]
        v = self.x
        K = np.exp(self.S / R - self.E / (R * t[..., None, None]))
        a = 0.0 * (K[..., 0] + v)
        for _ in range(10):
            u = np.exp(a)
            L = outer(u, u) * K
            P = L * v[..., None, :]
            r = P.sum(-1)
            if np.max(abs(r - 1)) < 1e-12:
                break
            a -= np.linalg.solve(self.I + P / r[..., None], np.log(r)[..., None])[
                ..., 0
            ]
        else:
            raise ArithmeticError("pair balance")
        self.last = (t.copy(), a, L, P)
        return self.last[1:]

    def partials(self, t):
        a, L, P = self.solve(t)
        solve = lambda y: np.linalg.solve(self.I + P, (P * y).sum(-1, keepdims=True))[
            ..., 0
        ]
        h = solve(self.E)
        w = solve((h[..., None] + h[..., None, :] - self.E) ** 2)
        rt = R * np.asarray(t)[..., None]
        return Z * np.stack((rt * a, h, w * R / rt**2))

    def bulk(self, t):
        return (self.partials(t) * self.x).sum(-1)

    def hessian(self, t):
        a, L, P = self.solve(t)
        return -Z * R * np.asarray(t)[..., None, None] * np.linalg.solve(self.I + P, L)

    def curvature(self, t):
        return stability(self.x, self.hessian(t), t)


REFS = {k: Reference(k) for k in ["SP", "RK", "MQ"]}

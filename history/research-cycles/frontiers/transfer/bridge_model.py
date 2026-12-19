"""Conserved incidence exchange in a mixed triplet with a random fourth ion."""

from dataclasses import dataclass
from functools import lru_cache
from itertools import product

from base_model import c, polar, R, V12, CORE, bridge, indices, KEYS, OUT
import numpy as np


@lru_cache(None)
def contrasts(s, a, feedback=True):
    _, _, b, A, p, T, _ = polar(s, a)
    B = 6 * p / (1 - (b[:, None] + b) / 2) if feedback else 6 * p
    E = A - B

    def costs(q):
        return q.sum(1) - q[[1, 0, 0], [2, 2, 1]]

    return costs(E / (R * (T[:, None] + T) / 2)), costs(E)


def response(x, d, law):
    """Scalar f, x gradient, x Hessian, <E>/RT and Var(E)/(RT)^2 at a triplet."""
    if law == "mean":
        return x @ d, d, np.zeros((3, 3)), x @ d, 0.0
    if law == "both":
        w = np.cosh(d)
        first = -d * np.sinh(d)
    elif law == "eq":
        w = np.exp(-d)
        first = d * w
    else:
        raise ValueError(law)
    slope = w - 1.0
    Z = 1 + x @ slope
    v = -slope / Z
    avg = x @ first / Z
    var = x @ (w * d**2) / Z - avg**2
    return -np.log(Z), v, np.outer(v, v), avg, var


def repeat(x, d, law, t, thermal):
    P = 6 * x.prod()
    v = P / x
    h = P * (1 - np.eye(3)) / np.outer(x, x)
    y, b, H, e, w = response(x, d, law)
    return c.Derivative(
        P * y,
        P * b + y * v,
        P * H + y * h + np.outer(v, b) + np.outer(b, v),
        P * e if thermal else 0.0,
        P * w / t if thermal else 0.0,
    ) * (R * t)


@dataclass(frozen=True)
class Exchange(c.Canonical):
    law: str
    center: bool = False
    thermal: bool = False
    feedback: bool = True

    @property
    def name(self):
        return "_".join(
            [
                self.law,
                "offset" if self.center else "raw",
                "energy" if self.thermal else "entropy",
            ]
        ) + ("" if self.feedback else "_bare")

    @property
    def cost(self):
        return 9 + int(self.thermal) + int(self.center) + int(not self.feedback)

    def affected(self, s, a):
        return len(s) > 2

    def calc(self, s, a, x, t):
        z = V12.state(s, a, x, t)
        for ix, tri in indices(s):
            D, E = contrasts(tri, a, self.feedback)
            d = E / (R * t) if self.thermal else D
            if self.center:
                d = d - d.mean()
            m = repeat(x[ix], d, self.law, t, self.thermal)
            z.g += m.g
            z.v[ix] += m.v
            z.h[np.ix_(ix, ix)] += m.h
            z.enthalpy += m.enthalpy
            z.cp += m.cp
        return z


@dataclass(frozen=True)
class Parent(c.Canonical):
    model: object

    def calc(self, s, a, x, t):
        return self.model.state(s, a, x, t)

    def affected(self, s, a):
        return len(s) > 2


def library():
    ms = {**c.ps.controls(), "core": Parent(CORE), "v12": Parent(V12)}
    cost = {"core": 5, "v12": 8}
    for law, k, h in product(("mean", "eq", "both"), (False, True), (False, True)):
        m = Exchange(law, k, h)
        ms[m.name] = m
        cost[m.name] = m.cost
    for tag, sgn in product(("b4", "b5", "b7", "q21", "m10", "shell"), (1, -1)):
        tree = c.tr.Tree(
            tuple(tag if sgn * bridge(s, a)["j"] > 0 else "none" for s, a in KEYS)
        )
        name = ("positive_" if sgn == 1 else "negative_") + tag
        ms[name] = tree
        cost[name] = 10
    return ms, cost


def fields():
    rows = []
    for s, a in KEYS:
        D, E = contrasts(s, a)
        d, e = contrasts(s, a, False)
        b = bridge(s, a)
        assert abs(b["j"] - D[1]) < 1e-10
        for i, key in enumerate(s):
            rows.append(
                dict(
                    s=s,
                    a=a,
                    key=key,
                    idx=i,
                    D=D[i],
                    D_bare=d[i],
                    E=E[i],
                    E_bare=e[i],
                    **b,
                )
            )
    return rows


if __name__ == "__main__":
    import sys

    out = OUT / "bridge"
    out.mkdir(exist_ok=True, parents=True)
    ms, cost = library()
    c.save(out / "fields.csv", fields())
    c.save(
        out / "choices.csv",
        [
            dict(
                model=k,
                choices=cost.get(k, "control"),
                compact=k in cost and cost[k] <= 10,
            )
            for k in ms
        ],
    )
    if "test" in sys.argv:
        c.test(ms, out)
    if "score" in sys.argv:
        c.evaluate(ms, out)

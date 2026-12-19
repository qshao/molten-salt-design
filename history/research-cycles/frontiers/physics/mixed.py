"""Variable-size ideal associates under measured binary coexistence constraints."""

from dataclasses import dataclass
from functools import lru_cache
from itertools import product
import json
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from equal import N, OUT, DATA, Pair
from integer import counts
from check_equal import (
    I,
    IR,
    up,
    down,
    dec,
    ip,
    feed,
    temp,
    exp,
    log,
    dot,
    inv,
    mix,
    minus,
    plus,
    diff,
    drives,
    hull,
    prepare,
    central,
)
from stress import raw, assay, plotted, box


def state(i, t):
    if i == 4:
        return [I(0), I(0)]
    H, c = {3: (24770, I(".05")), 5: (10448, I(".25"))}[i]
    q = H / (IR * t)
    v = exp(-q)
    assert min(up(v), up(c)) < down(feed(i)[0])
    r = log(1 - v)
    b = log(1 - c) + c * (log(c) + q) / (1 - c)
    if v < c:
        return [I(0), r]
    if c < v:
        return [I(0), b]
    return [I(0), hull([r, b])]


@lru_cache(None)
def binary_p(i, a, b):
    s = DATA[i].s
    x = feed(i)
    T = temp(15)
    t = hull([a + temp(i), b + temp(i)])
    return plus(minus(state(i, t), diff(s, t)), minus(mix(s, x, T), mix(s, x, t)))


@lru_cache(None)
def binary_box(i, rad):
    if rad == 0:
        return binary_p(i, 0, 0)
    # Outward dyadic slabs including the cap transition.
    n = 16 * rad
    pts = [binary_p(i, -rad + j / 8, -rad + (j + 1) / 8) for j in range(n)]
    return [hull(u) for u in zip(*pts)]


@lru_cache(None)
def invariant_box(lo, hi):
    x = feed(15)
    T = temp(15)
    if lo == hi == 0:
        return inv(N, T)
    mu = mix(N, x, T)
    pts = []
    for j in range(int(8 * lo), int(8 * hi)):
        t = T + I([j / 8, (j + 1) / 8])
        pts.append(plus(minus(inv(N, t), mix(N, x, t)), mu))
    return [hull(u) for u in zip(*pts)]


@dataclass(frozen=True)
class Trial:
    n: int = 13
    edges: tuple = (3, 5)
    rad: int = 0
    px: int = 0
    band: int = 0
    lo: float = 0
    hi: float = 0

    def fields(self):
        T = temp(15)
        p = invariant_box(self.lo, self.hi)
        assert self.px == 0
        y = feed(751)
        U = temp(751) - 10
        r = plus(p, minus(mix(N, y, U), mix(N, y, T)))
        ds = plus(ip([0.32, 0.34, 0.2]), [q - w.b for q, w in zip(inv(N, T), p)])
        assert all(v < 0 for v in drives(N, plus(r, ds), U).values())
        return p, [v - self.band * (1 / T - 1 / U) / IR for v in ds]

    def face(self, i):
        return binary_box(i, self.rad)

    def blocks(self):
        p, d = self.fields()
        x = feed(15)
        y = feed(751)
        assert min(d) > 0
        H = []
        for i in self.edges:
            ix = [N.index(k) for k in DATA[i].s]
            a = self.face(i)
            H.append((ix, minus(a, [p[k] for k in ix]), feed(i)))
        C = [v for m in range(1, self.n + 1) for v in counts(m)]
        rows = []
        idx = []
        for j, v in enumerate(C):
            m = sum(v)
            row = [I(1), v[0] - m * x[0], v[1] - m * x[1]]
            q = [exp(-m * s) if m == v[k] else I(0) for k, s in enumerate(p)]
            opts = (
                [q]
                if self.lo == self.hi or max(v) < m
                else [[r.a for r in q], [r.b for r in q]]
            )
            choices = [opts]
            for ix, a, u in H:
                if sum(v[k] for k in ix) != m:
                    choices.append([[I(0), I(0)]])
                    continue
                s = exp(dot([v[k] for k in ix], a))
                options = [s] if self.rad == 0 and self.lo == self.hi else [s.a, s.b]
                choices.append([[z, (v[ix[0]] - m * u[0]) * z] for z in options])
            for entry in product(*choices):
                rows.append(row + sum(entry, []))
                idx.append(j)
        b = [1, 0, 0, 1, 1, 1] + [1, 0] * len(H)
        return x, y, p, d, C, rows, np.array(idx), b


class Mixture:
    def __init__(self, o):
        self.o = o
        x, y, p, d, C, A, ix, b = o.blocks()
        self.x = x
        self.y = y
        self.p = p
        self.d = d
        self.C = C
        self.A = A
        self.ix = ix
        self.b = b
        self.B = np.array([central(row) for row in A])
        self.goal = np.array(b)
        X = central(x)
        Y = central(y)
        m = np.sum(C, axis=1)
        D = C - m[:, None] * Y
        self._float = []
        self._verified = []
        self.limits = []
        for k in range(3):
            i, j = [q for q in range(3) if q != k]
            w = central(d)[k]
            t = w * D[:, k] / (1 - X[k])
            u = w * (D[:, i] + D[:, k] * X[i] / (1 - X[k]))
            a = w * (Y[k] - X[k]) / (1 - X[k])
            c = w * (Y[i] - (1 - Y[k]) * X[i] / (1 - X[k]))
            self._float.append((t, u, a, c, o.n - m))
            delta = dot(y, p)
            lo = delta / y[i] - p[i] + p[j]
            hi = -p[i] - (delta / y[j] - p[j])
            self.limits.append(
                (int(np.floor(down(lo / d[k]))), int(np.ceil(up(hi / d[k]))))
            )
            aa = d[k] * (y[k] - x[k]) / (1 - x[k])
            cc = d[k] * (y[i] - (1 - y[k]) * x[i] / (1 - x[k]))
            T = [d[k] * (v[k] - sum(v) * y[k]) / (1 - x[k]) for v in C]
            U = [d[k] * (v[i] - sum(v) * y[i]) + s * x[i] for v, s in zip(C, T)]
            self._verified.append((T, U, aa, cc))

    def lp(self, k, l, h):
        t, u, a, c, diff = self._float[k]
        R = max(a + c * l, a + c * h)
        if R < -1e-10:
            return 1.0, []
        w = np.maximum(
            np.minimum(t + u * l, t + u * h),
            np.minimum(-1.0, np.maximum(t + u * l, t + u * h)),
        )
        cost = w * np.exp(np.minimum(100.0, w - np.maximum(0.0, R) * diff * (w > 0)))
        r = linprog(
            -self.goal,
            A_ub=self.B,
            b_ub=np.minimum(cost[self.ix], 1e4),
            bounds=(-1e4, 1e4),
            method="highs-ds",
            options={
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        if not r.success:
            raise ArithmeticError(r.message)
        return -r.fun, r.x.tolist()

    def generate(self):
        out = []
        for k in range(3):
            stack = [self.limits[k]]
            while stack:
                l, h = stack.pop()
                value, weights = self.lp(k, l, h)
                if value > 1e-6:
                    out.append([k, l, h, *weights])
                elif h - l < 1e-4 or self.lp(k, (l + h) / 2, (l + h) / 2)[0] <= 1e-6:
                    return None, (k, l, h, value)
                else:
                    mid = 0.5 * (l + h)
                    stack.extend([(mid, h), (l, mid)])
        return out, None

    def verify(self, proof):
        res = []
        for k in range(3):
            start, stop = self.limits[k]
            T, U, a, c = self._verified[k]
            for _, l, h, *w in [r for r in proof if r[0] == k]:
                assert l == start and l < h
                start = h
                domain = I([l, h])
                B = a + c * domain
                if not w:
                    assert B < 0
                    res.append(dict(k=k, l=l, h=h, margin=down(-B), kind="order"))
                    continue
                W = [I(v) for v in w]
                assert len(W) == len(self.b)
                cost = []
                for t, u, v in zip(T, U, self.C):
                    z = t + u * domain
                    if z.a >= -1:
                        z = z.a
                    elif z.b <= -1:
                        z = z.b
                    else:
                        z = I(-1)
                    penalty = max(I(0), B.b) * (self.o.n - sum(v)) if z > 0 else I(0)
                    cost.append(z * exp(z - penalty))
                slack = max(up(dot(r, W) - cost[j]) for r, j in zip(self.A, self.ix))
                value = down(dot(self.b, W) - I(float(max(slack, 0.0))))
                assert value > 0, (self.o, k, l, h, slack, value)
                res.append(
                    dict(k=k, l=l, h=h, margin=value, kind="dual", residual=slack)
                )
            assert start == stop
        return pd.DataFrame(res)


def run():
    for o in [
        Trial(),
        Trial(edges=(3, 4, 5)),
        Trial(n=4, edges=()),
        Trial(n=7, edges=(5,)),
    ]:
        a = Mixture(o)
        proof, failed = a.generate()
        print(o, len(proof or []), failed, flush=True)
        if proof is not None:
            print(a.verify(proof).groupby("k").margin.min(), flush=True)


if __name__ == "__main__":
    run()

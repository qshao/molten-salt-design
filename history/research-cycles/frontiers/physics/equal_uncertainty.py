"""Robust equal-size exclusion using a fixed invariant temperature and uncertain contacts."""

from functools import lru_cache
from itertools import product
from dataclasses import dataclass
import numpy as np
import pandas as pd
from equal import Pair, OUT, N
from check_equal import (
    I,
    IR,
    feed,
    temp,
    inv,
    diff,
    drives,
    prepare,
    dec,
    ip,
    exp,
    log,
    plus,
    minus,
    dot,
    down,
    up,
)
from stress import box, hull, assay, plotted, raw


@lru_cache(None)
def fixed():
    return prepare(Pair(ref=851.2))


@dataclass(frozen=True)
class Scenario:
    shift: float = 0
    px: int = 0
    energy: int = 0
    composition: float = 0
    band: int = 0
    subset: str = "012"

    @property
    def X(self):
        return assay(self.shift)

    @property
    def Y(self):
        return plotted(self.px, True)

    @property
    def ds(self):
        bias = self.band * (1 / temp(15) - 1 / self.U) / IR
        return [d - bias for d in ip([0.3, 0.3, 0.18])]

    @property
    def U(self):
        return I(self.u_text)

    @property
    def u_text(self):
        return f"{937.671568627451 - self.px * 500 / 408 - 1e-9:.10f}"

    def signs(self):
        assert self.U < temp(751) - 10 - self.px * I(500) / 408
        p = plus(inv(N, temp(15)), diff(N, temp(15)))
        z = raw(box(self.Y), "851.2", self.u_text)
        P = minus(minus(p, z), diff(N, self.U))
        D = drives(N, plus(P, ip([0.3, 0.3, 0.18])), self.U)
        assert max(v for v in D.values()) < 0
        return up(max(v for v in D.values()))


def categories(s, n):
    T, U, t, x, y, p, offset, F, B = fixed()
    V = [exp(n * v) for v in p]
    out = []
    for j in range(3):
        out.append((V[j], ip([int(k == j) for k in range(3)])))
    for j in map(int, s.subset):
        i, l = [k for k in range(3) if k != j]
        W = exp(n * (F[j] + I([-1, 1]) * s.energy / (IR * T)))
        P = W - V[i] - V[l]
        if not P > 0:
            continue
        C = B[j][i] + I([-1, 1]) * dec(s.composition)
        u = hull(
            [
                (w * c - V[i]) / (w - V[i] - V[l])
                for w, c in product([W.a, W.b], [C.a, C.b])
            ]
        )
        b = [u, 1 - u]
        b.insert(j, I(0))
        out.append((P.a, b))
    return out


def lines(k, xs, ys):
    # Compute y.v at all vertex pairs as an affine function of h.
    i = next(i for i in range(3) if i != k)
    return [
        (y[k] - (1 - y[k]) * x[k] / (1 - x[k]), y[i] - (1 - y[k]) * x[i] / (1 - x[k]))
        for x, y in product(xs, ys)
    ]


def relative(k, xs, ys, b):
    i = next(i for i in range(3) if i != k)
    return [
        ((b[k] - y[k]) / (1 - x[k]), b[i] - y[i] + (b[k] - y[k]) * x[i] / (1 - x[k]))
        for x, y in product(xs, ys)
    ]


def range_line(lines, h):
    return hull([a + c * h for a, c in lines])


def psi(u):
    # Lower convex bound on t (exp(t)-1); minimum at zero.
    if 0 in u:
        return I(0)
    z = u.a if u.a > 0 else u.b
    if z < -1:
        return -exp(I(-1)) - z
    return z * (exp(z) - 1)


def check(s, n, k, cats, limit=10):
    x, y = s.X, s.Y
    p = inv(N, temp(15))
    d = s.ds[k]
    assert d > 0
    i, j = [r for r in range(3) if r != k]
    yi = box(y)
    l = dot(yi, p)
    low = l / yi[i] - p[i] + p[j]
    high = -p[i] - (l / yi[j] - p[j])
    L = int(np.floor(down(low / d)))
    H = int(np.ceil(up(high / d)))
    direct = lines(k, x, y)
    contributions = [(w, relative(k, x, y, b)) for w, b in cats]

    def bound(a, b):
        h = I([a, b])
        v = -n * d * range_line(direct, h)
        for w, terms in contributions:
            v += w * psi(n * d * range_line(terms, h))
        return down(v)

    stack = [(L, H)]
    margin = np.inf
    windows = 0
    while stack:
        a, b = stack.pop()
        v = bound(a, b)
        if v > 0:
            margin = min(margin, v)
            windows += 1
            continue
        if b - a < 2 ** (-limit):
            return False, v, windows, a, b
        mid = 0.5 * (a + b)
        stack.extend([(mid, b), (a, mid)])
    return True, margin, windows, L, H


def audit(s, cap):
    rows = []
    mx = s.signs()
    for n in range(1, cap + 1):
        cats = categories(s, n)
        for k in range(3):
            status, margin, windows, lo, hi = check(s, n, k, cats)
            rows.append(
                dict(
                    **vars(s),
                    n=n,
                    k=k,
                    upper_drive=mx,
                    passed=status,
                    margin=margin,
                    segments=windows,
                    lo=lo,
                    hi=hi,
                    categories=len(cats),
                )
            )
        if not all(r["passed"] for r in rows[-3:]):
            break
    return rows


def run():
    records = []
    summary = []
    cases = [
        Scenario(),
        Scenario(energy=100, composition=0.01),
        Scenario(0.005, 2),
        Scenario(0.005, 2, 100, 0.01),
        Scenario(0.005, 2, 100, 0.01, 5000),
        Scenario(0.005, 2, 100, 0.01, 10000),
        Scenario(0.005, 2, 500, 0.02),
        Scenario(0.005, 2, subset=""),
        Scenario(subset=""),
    ]
    for subset in ["0", "1", "2", "01", "02", "12"]:
        cases.append(Scenario(0.005, 2, 100, 0.01, subset=subset))
    for s in cases:
        a = audit(s, 16)
        print(s, a[-1]["n"] - 1, flush=True)
        records.extend(a)
        summary.append(dict(**vars(s), excluded_through=a[-1]["n"] - 1))
    pd.DataFrame(records).to_csv(OUT / "uncertain_checks.csv", index=False)
    pd.DataFrame(summary).to_csv(OUT / "uncertain_counts.csv", index=False)


if __name__ == "__main__":
    run()

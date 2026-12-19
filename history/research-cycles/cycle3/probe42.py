"""Run necessary-condition tests for chloride temperatures and EMF."""

from joint42 import Test, test, inputs, idx
from context42 import OUT, save
from chloride_score42 import props, best
from itertools import combinations
import numpy as np
from math import log
from scipy.optimize import brentq


def means(a, b):
    return (b - a) / log(b / a)


def bound(px, extra, inds=(2, 3, 4)):
    p = inputs(Test(panel="none", activity=px, extra=extra))[1]
    a, b, c = [p[i] for i in inds]
    # At the outside limits, use monotonicity to bracket a common b.
    # Lower bound on first slope, upper bound on second.
    l = (b[2] - a[3]) / log(b[1] / a[0])
    u = (c[3] - b[2]) / log(c[0] / b[1])
    x1 = means(a[0], b[1])
    x2 = means(b[1], c[0])
    return l, u, (l - u) / (x2 - x1)


def compare():
    rows = []
    for px in [0, 2, 4, 6, 8]:
        for e in [0, 0.002, 0.004, 0.006, 0.008, 0.01, 0.012, 0.014]:
            for inds in combinations(range(6), 3):
                l, u, w = bound(px, e, inds)
                rows.append(
                    dict(
                        px=px,
                        extra=e,
                        ids="".join(str(i + 1) for i in inds),
                        l_mean=l,
                        u_mean=u,
                        L=max(w, 0.0),
                    )
                )
    save(OUT / "chloride_lipschitz.csv", rows)
    rows = []
    for name in ["38", "SP", "MQ6", best(), "ideal", "H"]:
        for n in [200, 1000, 2000]:
            x = np.linspace(0.00001, 0.99999, n + 1)
            y = np.array([props(name, 1 - c, 1138.15)["ratio"] for c in x])
            d = np.abs(np.diff(y) / np.diff(x))
            sl = d.max()

            def allowance(px):
                f = lambda e: bound(px, e)[2] - sl
                return brentq(f, 0, 0.05) if f(0) > 0 else 0

            rows.append(
                dict(
                    model=name,
                    n=n,
                    m=y.min(),
                    M=y.max(),
                    slope=sl,
                    slope_local=d[(x[:-1] > 0.80) & (x[:-1] < 0.89)].max(),
                    extra0=allowance(0),
                    extra4=allowance(4),
                    extra8=allowance(8),
                )
            )
    save(OUT / "chloride_slope.csv", rows)


def cases():
    for grid in [50, 100, 200, 400, 800]:
        for px in [-1, 0, 4, 8]:
            for s in ["current", "Kang"]:
                yield "mesh", Test(activity=px, mesh=grid, solid=s), 0
    for p in ["1970", "2022", "comb", "both", "none"]:
        for a in [-1, 0, 2, 4, 6, 8]:
            for e in (
                [0, 0.002, 0.004, 0.006, 0.008, 0.01, 0.015, 0.02]
                if a in (0, 4)
                else [0]
            ):
                yield "sources", Test(panel=p, activity=a, extra=e, mesh=200), 0
    for s in ["current", "Kang", "pure"]:
        for e in [3, 5, 7, 8, 9, 10, 11, 12, 15]:
            for d in [0.0, 100.0, 500.0]:
                yield "scale", Test(solid=s, eps=e, dh=d, mesh=200), 0
        for a in ["omit", "both", "a", "b"]:
            for j in range(4):
                yield "branch", Test(solid=s, anchor=a, flip=j, mesh=200), 0
    for i in [*idx, *range(-16, -10)]:
        for a in [-1, 4]:
            yield "leave", Test(skip=i, activity=a, mesh=200), 0
    for w in [0.0, 1.0, 2.0, 3.0, 4.0]:
        yield "width", Test(width=w, mesh=200), 0
    for s in ["current", "Kang"]:
        for eps in [8, 10]:
            yield "refine", Test(solid=s, eps=eps, mesh=100), 1
    for m, M in [(0, 3), (0.1, 2), (0.2, 2), (0.5, 1.5), (0.75, 1.25)]:
        for px in [-1, 0, 4, 8]:
            yield "curv", Test(m=m, M=M, activity=px, mesh=200), 0


def evaluate(v):
    group, q, k = v
    return dict(group=group, **q.__dict__, refine=k, L=test(q, k))


if __name__ == "__main__":
    import multiprocessing as mp

    with mp.Pool(4) as p:
        rows = p.map(evaluate, cases(), chunksize=2)
    save(OUT / "chloride_moments.csv", rows)
    compare()
    print(len(rows))

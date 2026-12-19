"""Numerical extrema of the normalized liquid Hessian, over simplex faces.

A small eigenvalue is an upper bound on the best possible uniform lower
curvature certificate. Search directions and compositions, never parameters.
"""

from itertools import combinations
from functools import lru_cache
import numpy as np
from scipy.optimize import minimize
from scipy.special import softmax
from context40 import OUT, base_H, correction, save, tangent
from curvature40 import ORDER, extend, RANGES


@lru_cache(None)
def evaluate(s, a, version):
    ops = extend(a, version)

    def value(x, t, details=False):
        d = tangent(x)
        h = base_H(s, a, x, t, "V12") + correction(s, a, x, ops)[2]
        if details:
            z, U = np.linalg.eigh(d.T @ h @ d)
            return 1 + z[0], 1 + z[-1], d @ U[:, 0], d @ U[:, -1]
        return 1 + np.linalg.eigvalsh(d.T @ h @ d)[0]

    return value


def optimize(s, a, version, t, seed):
    rng = np.random.default_rng(seed)
    law = evaluate(s, a, version)
    grid = [np.ones(len(s)) / len(s)]
    for alpha in (0.18, 0.6, 2.0):
        grid.extend(rng.dirichlet(np.full(len(s), alpha), 60))
    z = sorted([(law(x, t), j) for j, x in enumerate(grid) if min(x) > 1.0e-11])

    def f(v):
        return law(softmax(np.r_[v, 0]), t)

    best = z[0][0]
    x = grid[z[0][1]]
    for v, j in z[:6]:
        xx = grid[j]
        y = np.log(xx[:-1] / xx[-1])
        res = minimize(
            f,
            np.clip(y, -22, 22),
            bounds=[(-22.0, 22.0)] * len(y),
            method="L-BFGS-B",
            options=dict(maxiter=200, gtol=1e-9, ftol=1e-13),
        )
        if res.fun < best:
            best = res.fun
            x = softmax(np.r_[res.x, 0])
    mn, mx, w, u = law(x, t, True)
    assert abs(mn - best) < 1e-9
    return dict(
        version=version,
        halide=a,
        T=t,
        cations=s,
        minimum_seen=mn,
        coincident_max=mx,
        feed="/".join(map(str, x)),
        direction="/".join(map(str, w)),
    )


def search():
    rows = []
    for version in ("published", "extrapolate", "alternative"):
        for a in ("F", "Cl"):
            for t in RANGES:
                values = []
                for m in range(2, 6):
                    for j, u in enumerate(combinations(ORDER, m)):
                        s = "".join(u)
                        r = optimize(s, a, version, t, 8251 + j + 50 * m + t)
                        values.append(r)
                rows.extend(values)
                save(OUT / "extrema.csv", rows)
                b = min(values, key=lambda r: r["minimum_seen"])
                print(version, a, t, b["cations"], b["minimum_seen"], flush=True)


if __name__ == "__main__":
    search()

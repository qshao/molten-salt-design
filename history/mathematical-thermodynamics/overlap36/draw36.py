"""Gibbs interpolation controlled by repeated, preferential neighbor draws."""

from itertools import product
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from ladder35 import read, save, R
from audit36 import DATA, LAWS, MASKS
from cluster_checks36 import M, choose, folds, MODES
from combine36 import VOLS
from volume36 import base, shift, tangent, screening, ORDER
from ten36 import COLUMNS, VALID, stats
from rubidium36 import polar, drives
from third36 import vapor


@dataclass(frozen=True)
class Draw:
    start: str
    stop: str
    feature: str = "uniform"
    draws: int = 2

    @property
    def key(self):
        return (
            self.start
            if self.start == self.stop
            else f"{self.start}_{self.stop}_{self.feature}_{self.draws}"
        )

    def __call__(self, s, a, x, t):
        return LAWS["C1"](s, a, x, t) + R * t * adjust(self, s, a, x)[0]


SELECTORS = list(
    product(("uniform", "area", "field", "spring", "compliance"), (2, 3, 6))
)
PAIRS = [(p, q) for p in VOLS for q in VOLS if p != q]
LIB = [Draw(k, k) for k in VOLS] + [
    Draw(p, q, f, n) for f, n in SELECTORS for p, q in PAIRS
]
INDEX = np.flatnonzero(M)


@lru_cache(None)
def bias(s, a, feature):
    d, k, *_ = polar(s, a)
    y = {
        "uniform": np.ones_like(d),
        "area": d**2,
        "field": d**-2,
        "spring": k,
        "compliance": 1 / k,
    }[feature]
    return y / np.mean(y)


def coincidence(s, a, x, feature, n):
    w = bias(s, a, feature)
    b = w / (w @ x)
    y = b * x
    value = np.sum(y**n)
    u = n * b * y ** (n - 1)
    gradient = u - n * value * b
    H = (
        np.diag(n * (n - 1) * b**2 * y ** (n - 2))
        - n * (np.outer(u, b) + np.outer(b, u))
        + n * (n + 1) * value * np.outer(b, b)
    )
    return value, gradient, H


def blend(P, Q, selector, x):
    value, u, H = selector
    dg = Q[1] - P[1]
    dm = Q[0] - P[0]
    g = P[1] + value * dg
    mu = P[0] + value * dm + dg * (u - x @ u)
    # On the tangent plane, partial molars and gradients differ by a constant.
    h = (1 - value) * P[2] + value * Q[2] + dg * H + np.outer(u, dm) + np.outer(dm, u)
    return mu, g, h


def adjust(law, s, a, x):
    p = shift(VOLS[law.start], s, a, x)
    if law.start == law.stop or len(s) < 3:
        return p
    return blend(
        p,
        shift(VOLS[law.stop], s, a, x),
        coincidence(s, a, x, law.feature, law.draws),
        x,
    )


def states(s, a, x):
    W = {k: shift(v, s, a, x) for k, v in VOLS.items()}
    yield from W.values()
    for f, n in SELECTORS:
        weights = coincidence(s, a, x, f, n)
        for i, j in PAIRS:
            yield blend(W[i], W[j], weights, x)


def guards():
    yield from screening()
    grid = {}
    for q in read("volume_limits"):
        x = np.maximum(np.round([float(q[k]) for k in ORDER], 9), 1.0e-11)
        grid[q["a"], tuple(x / x.sum()), round(float(q["T"]), 7)] = 0
    for a, u, t, i, j, v in product(
        ("F", "Cl"),
        (0.002, 0.005, 0.01, 0.02, 0.05),
        (450.0, 750.0, 1000.0, 1500.0),
        range(5),
        range(5),
        (0.15, 0.34, 0.5),
    ):
        if i == j:
            continue
        x = np.full(5, u)
        x[i] = v
        x[j] = 1 - v - 3 * u
        grid[a, tuple(x), t] = 0
    for a, y, t in grid:
        x = np.array(y)
        D = tangent(x)
        yield (
            ORDER,
            a,
            x,
            D,
            np.array([np.eye(4) + D.T @ base(ORDER, a, x, t) @ D]),
            [t],
        )


def assess():
    floor = np.full(len(LIB), np.inf)
    where = [None] * len(LIB)
    count = 0
    for s, a, x, D, B, ts in guards():
        count += len(ts)
        A = np.array([q[2] for q in states(s, a, x)])
        mat = B[None, :, :, :] + (D.T @ A @ D)[:, None, :, :]
        rho = np.linalg.eigvalsh(mat)[..., 0]
        v = rho.min(1)
        for i in np.flatnonzero(v < floor):
            where[i] = [s, a, ts[rho[i].argmin()], "/".join(map(str, x))]
        floor = np.minimum(floor, v)
    save(
        "draw_guard",
        "law cases low s a T x",
        [[v.key, count, floor[i], *where[i]] for i, v in enumerate(LIB)],
    )
    return floor


def compare(floor):
    E = np.full((len(LIB), len(DATA)), np.nan)
    for q in read("final_points"):
        if q["law"] == "C1":
            E[:, int(q["id"])] = float(q["error"])
    points = []
    roots = np.ones(len(LIB), bool)
    for i in INDEX:
        q = DATA[i]
        x = np.array(q.x)

        @lru_cache(None)
        def potential(t):
            return LAWS["C1"](q.s, q.a, x, t)

        for j, (mu, g, h) in enumerate(states(q.s, q.a, x)):

            def fun(t):
                return max(
                    (d, k)
                    for k, d in drives(q.s, q.a, potential(t) + R * t * mu, t).items()
                )

            ts = np.linspace(400.0, 1550.0, 24)
            count = np.count_nonzero(np.diff([fun(t)[0] > 0 for t in ts]))
            t = brentq(lambda t: fun(t)[0], 400.0, 1550.0)
            slope = (fun(t - 0.01)[0] - fun(t + 0.01)[0]) / 0.02
            roots[j] &= count == 1 and slope > 0
            E[j, i] = t - q.t
            points.append(
                [LIB[j].key, i, q.id, q.t, t, fun(t)[1], t - q.t, count, slope]
            )
    save("draw_points", "law id key target T phase error roots slope", points)
    good = (floor >= 0.1) & roots
    rows = []
    for j, model in enumerate(LIB):
        p = vapor(model)
        for k, m in [
            ("larger", M),
            ("transfer", MASKS["transfer"]),
            ("section", MASKS["section_S5"]),
            ("combined", VALID),
        ]:
            rows.append(
                [
                    model.key,
                    floor[j],
                    int(roots[j]),
                    int(good[j]),
                    p,
                    k,
                    *stats(E[j], m),
                ]
            )
    save("draw_scores", "law low normal screened pressure group " + COLUMNS, rows)
    checks = []
    out = []
    assert np.all(good[:3])
    print(len(LIB), good.sum())
    for subset, S in (("fixed", np.arange(3)), ("adaptive", np.flatnonzero(good))):
        for mode in MODES:
            for kind in ("fit", "system", "cation", "anion"):
                e = np.full(len(DATA), np.nan)
                for which, key, mask in [("fit", "all", M), *folds()]:
                    if kind != which:
                        continue
                    train = M if kind == "fit" else M & ~mask
                    j = S[choose(E[S], train, mode)]
                    for i in np.flatnonzero(M & mask):
                        checks.append(
                            [
                                subset,
                                mode,
                                kind,
                                key,
                                LIB[j].key,
                                train.sum(),
                                i,
                                E[j, i],
                            ]
                        )
                        if np.isnan(e[i]) or abs(E[j, i]) > abs(e[i]):
                            e[i] = E[j, i]
                assert np.isfinite(e[M]).all()
                out.append([subset, mode, kind, *stats(e, M)])
    save("draw_folds", "pool mode omit held law n_train id error", checks)
    save("draw_transfer", "pool mode omit " + COLUMNS, out)


if __name__ == "__main__":
    compare(assess())

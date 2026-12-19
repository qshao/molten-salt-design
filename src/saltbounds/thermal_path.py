"""Temperature sensitivity at the calorimetric reference, using nodal curvatures.

An alternative discretization integrates the linear nodal basis directly.
The objective is the KCl log activity at 0.725 and 1070.51 K.
"""

from functools import lru_cache
from scipy.optimize import brentq, linprog, root
import numpy as np
from .data import observations, primaries, require
from .properties import drops, events
from .thermo import coeff, R as gas_constant

R = float(gas_constant)
T0 = 1070.51
records = sorted(observations().items(), key=lambda kv: kv[1][0])
X, T = np.array([v for _, v in records], float).T
labels = primaries()
phase = [labels[k] for k, _ in records]
te = np.array([float(events()[k]) for k, _ in records])
d, q, width, _, _ = np.array(drops("shared"), float).T


def fusion(s, t):
    a, b, c, e, F = map(float, coeff[s])
    return a + t * (
        b + c * t + e * np.log(t)
    ) + F / t, a - c * t * t - e * t + 2 * F / t


grid = np.unique(
    np.round(np.r_[np.linspace(0, 1, 101), X, d, 0.582, 0.5824, 0.725], 14)
)
n = len(grid)


@lru_cache(None)
def partial(x, s):
    # integrate piecewise-linear hat functions against the linear partial weight
    # -u over [0,x] or -(1-u) over [x,1] by exact two-node quadrature
    return integrate(grid, x, s)


def integrate(g, x, s):
    l, r = g[:-1], g[1:]
    lo, hi = (np.maximum(l, x), r) if s else (l, np.minimum(x, r))
    h = np.maximum(hi - lo, 0)
    z = np.zeros(len(g))
    for u in (lo + h * (0.5 - 0.5 / np.sqrt(3)), lo + h * (0.5 + 0.5 / np.sqrt(3))):
        v = -h / 2 * (1 - u if s else u)
        z[:-1] += v * (r - u) / (r - l)
        z[1:] += v * (u - l) / (r - l)
    return z


def Q(t):
    return 1 - T0 / t - np.log(t / T0)


def check(vec, c, g=grid):
    m = len(g)
    f, h = vec[:m], vec[m : 2 * m]

    @lru_cache(None)
    def ps(x, s):
        p = integrate(g, x, s)
        return p @ f, 1000 * R * (p @ h)

    def loga(x, s, t):
        a, b = ps(x, s)
        return np.log(x if s else 1 - x) + a + b / (R * t) + c * (x - s) ** 2 * Q(t) / R

    def D(x, s, t):
        return loga(x, s, t) + fusion(s, t)[0] / (R * t)

    def excess(x):
        return (1 - x) * ps(x, 0)[1] + x * ps(x, 1)[1]

    def final(x):
        return brentq(lambda t: max(D(x, s, t) for s in (0, 1)), 600, 1100)

    temp = np.array([final(x) for x in X])
    ans = root(lambda z: [D(z[0], s, z[1]) for s in (0, 1)], [0.582, 625])
    require(ans.success, "invariant root")
    xe, teq = ans.x
    require(max(abs(ans.fun)) < 1e-8, "invariant residual")
    require(all(D(x, i, t) > -1e-8 for x, t, i in zip(X, temp, phase)), "primary phase")
    residual = (
        np.array([excess(x) for x in d])
        - q
        + 1630 * (1 - d) * vec[-2]
        + 1770 * d * vec[-1]
    )
    # minimum partial enthalpies at endpoints or H'' zeros on each segment
    margin = np.inf
    for t in (600, 1100):
        hh = R * 1000 * h - 2 * c * (t - T0)
        pts = [0, 1] + [
            a - (b - a) * p / (v - p)
            for a, b, p, v in zip(g, g[1:], hh, hh[1:])
            if p * v < 0
        ]
        for s in (0, 1):
            margin = min(
                margin,
                min(
                    fusion(s, t)[1] + ps(x, s)[1] + c * (x - s) ** 2 * (t - T0)
                    for x in pts
                ),
            )
    # With h positive, c>=0 contributes nonnegative curvature. c<0 gives concavity in 1/T.
    stability = min(
        (4 + f + 1000 * h / t - 2 * min(0, c) * Q(t) / R).min() for t in (600, 1100)
    )
    return dict(
        H582=excess(0.582),
        a900=np.exp(loga(0.582, 0, 900)),
        aHot=np.exp(loga(0.725, 0, T0)),
        xe=xe,
        te=teq,
        err=max(abs(temp - T)),
        rms=np.sqrt(np.mean((temp - T) ** 2)),
        gamma=1 + 0.725 * 0.275 * np.interp(0.725, g, f + 1000 * h / T0),
        composition_J=R
        * T0
        * 0.001
        * (1 + 0.725 * 0.275 * np.interp(0.725, g, f + 1000 * h / T0))
        / 0.275,
        temperature_J=abs(ps(0.725, 0)[1]) / T0,
        latent=(1 - xe) * fusion(0, teq)[1]
        + xe * fusion(1, teq)[1]
        + excess(xe)
        + c * xe * (1 - xe) * (teq - T0),
        earlier=max(abs(te - teq)),
        max_drop_ratio=max(abs(residual) / width),
        refK=vec[-2],
        refLi=vec[-1],
        gxx_lower=stability,
        min_dissolution=margin,
        max_slope=max(max(abs(np.diff(k) / np.diff(g))) for k in [h, f]),
        fmin=min(f),
        hmin=min(h),
    )


def solve(c, on=False):
    A = []
    b = []

    def add(row, upper):
        A.append(row)
        b.append(upper)

    def obs(x, s, t, sign):
        p = partial(x, s)
        base = (
            np.log(x if s else 1 - x)
            + fusion(s, t)[0] / (R * t)
            + c * (x - s) ** 2 * Q(t) / R
        )
        add(sign * np.r_[p, p * 1000 / t, 0.0, 0.0], -sign * base - 1e-5)

    for x, t, i in zip(X, T, phase):
        for s in (0, 1):
            obs(x, s, t + 2, 1)
        obs(x, i, t - 2, -1)
    if on:
        for s in (0, 1):
            obs(0.5824, s, 625.15, 1)
            obs(0.5824, s, 624.15, -1)
    for i, x in enumerate(d):
        p = (1 - x) * partial(x, 0) + x * partial(x, 1)
        for sign in [-1, 1]:
            add(
                sign
                * np.r_[
                    np.zeros(n), p, 1630 * (1 - x) / (1000 * R), 1770 * x / (1000 * R)
                ],
                (width[i] + sign * q[i] - 1) / (1000 * R),
            )
    I = np.eye(2 * n + 2)
    for i in [0, n]:
        for j, dx in enumerate(np.diff(grid)):
            for sign in [-1, 1]:
                add(sign * (I[i + j + 1] - I[i + j]), 11.99 * dx)
    for t in [600, 1100]:
        for j in range(n):
            add(-I[j] - 1000 / t * I[j + n], 3.99 - 2 * min(c, 0) * Q(t) / R)
        for s in (0, 1):
            for x in grid:
                p = partial(x, s)
                add(
                    -np.r_[np.zeros(n), p, 0.0, 0.0],
                    (fusion(s, t)[1] + c * (x - s) ** 2 * (t - T0) - 100) / (1000 * R),
                )
    P = partial(0.725, 0)
    res = linprog(
        -np.r_[P, 1000 / T0 * P, 0.0, 0.0],
        A_ub=A,
        b_ub=b,
        bounds=[(-3.99, None)] * n + [(0.001, None)] * n + [(-0.99999, 0.99999)] * 2,
        options={"primal_feasibility_tolerance": 1e-9},
    )
    require(res.success, res.message)
    return res.x


def cp_errors(c):
    t = np.array([698.15, 713.15, 733.15, 743.15, 758.15, 773.15, 788.15, 803.15])
    cp = np.array([65.15, 63.30, 62.80, 62.74, 62.35, 61.85, 61.71, 61.48])
    calc = 0.593 * (67.693 - 0.00946 * (t - 600)) + 0.407 * 73.597 + c * 0.593 * 0.407
    pct = 100 * (calc / cp - 1)
    return dict(
        cp_rms=np.mean((calc - cp) ** 2) ** 0.5,
        cp_max=max(abs(calc - cp)),
        pct_min=min(pct),
        pct_max=max(pct),
    )


def verified(v, c, g=grid, fixed=False):
    g = np.asarray(g, dtype=float)
    v = np.asarray(v, dtype=float)
    require(
        g.ndim == 1
        and len(g) >= 2
        and g[0] == 0
        and g[-1] == 1
        and np.all(np.diff(g) > 0)
        and np.isfinite(c)
        and v.shape == (2 * len(g) + 2,)
        and np.isfinite(v).all(),
        "thermal curve data",
    )
    row = check(v, c, g)
    require(
        row["gxx_lower"] > 0 and row["min_dissolution"] > 0 and row["hmin"] > 0,
        "phase stability",
    )
    require(row["max_slope"] < (24 if fixed else 12) and row["err"] < 2, "thermal path")
    if fixed:
        require(
            c == 0
            and np.allclose(
                v[len(g) : 2 * len(g)],
                (34386 + 2262 * g) / (1000 * R),
                rtol=0,
                atol=1e-12,
            ),
            "fixed heat",
        )
    else:
        require(
            row["max_drop_ratio"] < 1 and max(abs(v[-2:])) <= 1, "transfer constraints"
        )
    return {**row, **cp_errors(c)}

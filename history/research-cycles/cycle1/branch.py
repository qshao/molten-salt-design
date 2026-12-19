"""Dual exclusion at a last-solid observation, preserving every binary limit.

For any candidate winning solid at high feed B, combine an upper bound on
its precipitation drive, upper-liquid constraints at other feeds, and
convexity constraints. Only multipliers of necessary inequalities are solved.
Use exact rational cancellation for the free polynomial amplitudes.
"""

from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from scipy.optimize import linprog
from scipy.special import xlogy
from context40 import DATA, MODEL, OPS, R, base_H, correction, drives
from dual36 import directions, powers, simplex, solve_exact
from core import LAWS

F0 = F(0)
F1 = F(1)
UNIT = tuple(tuple(F(int(i == j)) for j in range(3)) for i in range(3))
PAIRS = {"NK": (0, 1, F(24770), F("0.05")), "KC": (1, 2, F(10448), F(".25"))}
S = "NKC"
HAL = "F"
FEEDS = [15, *range(749, 768)]
for i in FEEDS:
    assert DATA[i].s == S and DATA[i].a == HAL


def mix(i, j, u):
    return tuple(u * v + (1 - u) * w for v, w in zip(UNIT[i], UNIT[j]))


def composition(i):
    x = DATA[i].x
    if i == 15:
        return tuple(F(v, 100) for v in (24, 21, 55))
    if i in [749, 750, 751]:
        u = (F({749: "236.5", 750: "246", 751: "269"}[i]) - F("152.5")) / F("460.5")
        r = F(".382")
        c = (1 - u) / (1 + r)
        b = (u, r * c, c)
        assert np.max(abs(np.array(b, float) - x)) < 1e-12 and sum(b) == 1
        return b
    raise ValueError(i)


def dot(x, y):
    return sum(u * v for u, v in zip(x, y))


def terms(n, x, y, kind):
    c = [p / q for p, q in zip(y, x)]
    k = []
    for ex in powers(n):
        prod = x[0] ** ex[0] * x[1] ** ex[1] * x[2] ** ex[2]
        h = dot(c, ex)
        k.append(
            prod
            * (dot([v * v for v in c], ex) - h * h if kind == "curve" else 1 - n + h)
        )
    return np.array(k, dtype=object)


def parent(name):
    if name == "bridge":
        return MODEL
    return LAWS[name]


def cost(t, k, y, f):
    z = np.array(y, float)
    g = -z @ f
    if len(k) == 2:
        idx = PAIRS[k][0]
        g += float(PAIRS[k][2]) * z[idx] + R * t * xlogy(z, z).sum()
    return g


def competitors(grain):
    for j, k in enumerate(S):
        yield k, UNIT[j]
    for k, (i, j, p, c) in PAIRS.items():
        for q in range(1, grain + 1):
            yield k, mix(i, j, c * q / grain)


@lru_cache(None)
def probes(order):
    rows = []
    for z in simplex(order):
        for u in directions():
            d = tuple(F(k) for k in u)
            rows.append((z, d))
    return rows


@lru_cache(None)
def hessians(name, t, order):
    data = []
    for j, (z, v) in enumerate(probes(order)):
        x, d = np.array(z, float), np.array(v, float)
        h = base_H(S, HAL, x, t, "V12")
        if name == "bridge":
            h = h + correction(S, HAL, x, OPS)[2]
        elif name != "V12":
            raise ValueError(name)
        data.append(
            ("curve", str(j), z, v, R * t * np.sum(d * d / x), R * t * (d @ h @ d))
        )
    return data


def prep(t, ids, name, alpha, order, feeds):
    vals = drives(S, HAL, np.zeros(3), t)
    f = np.array([vals[k] for k in S])
    rows = []
    for i in ids:
        x = feeds[i]
        m = parent(name)(S, HAL, np.array(x, float), t)
        for k, y in competitors(20):
            val = np.array(y, float) @ m - cost(t, k, y, f)
            rows.append(("upper", str(i) + "_" + k, x, y, val))
    if order:
        rows.extend(
            (kind, j, z, v, -((1 - alpha) * ideal + exc))
            for kind, j, z, v, ideal, exc in hessians(name, t, order)
        )
    return rows


def design(rows, n):
    ex = np.array(powers(n))
    x = np.array([q[2] for q in rows], float)
    v = np.array([q[3] for q in rows], float)
    u = v / x
    z = u @ ex.T
    curve = np.array([r[0] == "curve" for r in rows])
    return np.prod(x[:, None, :] ** ex, axis=2) * np.where(
        curve[:, None], (u * u) @ ex.T - z * z, z + 1 - n
    )


def optimize(rows, A, n, target):
    coefficients = np.array([r[4] for r in rows])
    scale = np.array([0.015 if r[0] == "curve" else 1.0 for r in rows])
    B = A * scale[:, None]
    q = list(terms(n, target[2], target[3], "upper"))
    z = linprog(
        -scale * coefficients / 1000,
        A_eq=(B / np.max(abs(B), axis=0)).T,
        b_eq=np.array(q, float) / np.max(abs(B), axis=0),
        method="highs-ds",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
        },
    )
    if not z.success or 1000 * z.fun + target[4] >= -1e-7:
        return None
    active = np.flatnonzero(z.x > 1.0e-10)
    selected = [rows[u] for u in active]
    M = [list(terms(n, r[2], r[3], r[0])) for r in selected]
    weights = solve_exact(M + [[-v for v in q]])
    if weights is None or weights[-1] <= 0:
        return None
    w = [v / weights[-1] for v in weights[:-1]]
    assert all(dot(w, r) == a for r, a in zip(zip(*M), q)) and min(w) >= 0
    val = target[4] - dot([float(v) for v in w], [r[4] for r in selected])
    if val >= -1e-5:
        return None
    return val, [(r, v) for r, v in zip(selected, w) if v]


def prove(
    n,
    alpha,
    order=10,
    name="bridge",
    t=None,
    ids=(15,),
    target=751,
    tol=10,
    thermal="free",
    size=0.0,
    delta=None,
    offset=None,
):
    t = DATA[target].t - tol if t is None else t
    assert max(DATA[i].t + tol for i in ids) < t + 1e-6
    feeds = {i: composition(i) for i in [*ids, target]}
    if delta:
        feeds.update(delta)
    for q in feeds.values():
        assert sum(q) == 1 and min(q) > 0
    rows = prep(t, ids, name, alpha, order, feeds)
    if thermal != "free":
        for i in ids:
            ts = DATA[i].t + tol + (offset or {}).get(i, 0.0)
            assert ts < t
            for kind, code, x0, v0, val in prep(ts, [i], name, alpha, 0, feeds):
                if thermal == "entropy" or thermal == "gh":
                    # delta_H_i >= -size implies a bound via Gibbs-Helmholtz.
                    b = val * t / ts - size * (t / ts - 1)
                elif thermal == "enthalpy":
                    b = val
                elif thermal == "secant":
                    # Maximum drive at fixed A falls by at least size*(t-ts).
                    mv = parent(name)(S, HAL, np.array(x0, float), t)
                    dv = drives(S, HAL, np.zeros(3), t)
                    ff = np.array([dv[k] for k in S])
                    b = (
                        np.array(v0, float) @ mv
                        - cost(t, code.split("_")[1], v0, ff)
                        + size * (t - ts)
                    )
                else:
                    raise ValueError(thermal)
                rows.append((kind, code + "_early", x0, v0, b))
    A = design(rows, n)
    x = feeds[target]
    m = parent(name)(S, HAL, np.array(x, float), t)
    vals = drives(S, HAL, np.zeros(3), t)
    f = np.array([vals[k] for k in S])
    data = []
    checks = []

    def test(k, y):
        val = np.array(y, float) @ m - cost(t, k, y, f)
        r = ("target", str(target) + "_" + k, x, y, val)
        ans = optimize(rows, A, n, r)
        if ans is None:
            return None
        return ans

    for j, k in enumerate(S):
        ans = test(k, UNIT[j])
        data.append((k, None, None, ans[0] if ans is not None else None))
        if ans is not None:
            checks.append((k, UNIT[j], ans))
    for k, (i, j, p, c) in PAIRS.items():
        cache = {}

        def check(u):
            if u not in cache:
                cache[u] = test(k, mix(i, j, u))
            return cache[u]

        def split(lo, hi, depth=0):
            # For every allowed y in [lo,hi], the unknown drive is linear
            # minus ideal entropy in y. Its secant error can be computed exactly.
            a, b = check(lo), check(hi)
            if a is None or b is None:
                data.append((k, lo, hi, None))
                return

            def ent(u):
                return xlogy(u, u) + xlogy(1 - u, 1 - u)

            low, h = float(lo), float(hi)
            slope = (b[0] - a[0]) / ((h - low) * R * t) + (ent(h) - ent(low)) / (
                h - low
            )
            v = np.clip(1 / (1 + np.exp(-np.clip(slope, -100, 100))), low, h)
            cap = a[0] + R * t * (ent(low) + slope * (v - low) - ent(v))
            if cap < -1e-5 or depth >= 9:
                data.append((k, lo, hi, cap if cap < -1e-5 else None))
            else:
                split(lo, (lo + hi) / 2, depth + 1)
                split((lo + hi) / 2, hi, depth + 1)

        split(F0, c)
        for v, r in cache.items():
            if r is not None:
                checks.append((k, mix(i, j, v), r))
    desc = dict(
        parent=name,
        degree=n,
        alpha=alpha,
        order=order,
        T_K=t,
        tol=tol,
        upper_ids="/".join(map(str, ids)),
        target=target,
        thermal=thermal,
        size=size,
    )
    summary = desc.copy()
    for k in [*S, *PAIRS]:
        r = [row[3] for row in data if row[0] == k]
        summary[k] = max(r) if None not in r else ""
    summary["excluded"] = int("" not in [summary[k] for k in [*S, *PAIRS]])
    summary["trials"] = len(checks)
    return summary, data, checks


if __name__ == "__main__":
    for t in ["free", "entropy"]:
        for n in range(3, 8):
            r, _, _ = prove(n, 0, order=10, thermal=t)
            print(r, flush=True)

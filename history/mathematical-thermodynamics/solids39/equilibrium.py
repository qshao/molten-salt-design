"""Solid-support construction at fixed bulk composition. All energies in J/mol salt."""

from functools import lru_cache
from pathlib import Path
import sys
import csv
import numpy as np
from scipy.special import softmax
from scipy.optimize import brentq, root, linprog

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE.parent / "exchange38"))
from core import DATA, R, IDS, BIG, law, drives, upper, base_H, correction, tangent  # noqa: E402,F401
from route import selected  # noqa: E402
from events36 import solids  # noqa: E402
from solids36 import solid_max, trans  # noqa: E402

PARENT, OPS = selected()["bridge"]
MODEL = law(PARENT, OPS)


def save(name, rows):
    with (OUT / (name + ".csv")).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def fmt(z):
    return "/".join(f"{p:.10f}" for p in z)


def states(s, a, mu, t, W=2500.0, joint=False):
    # Reconstruct the exact minimizing solid compositions as well as the drives.
    collective = W == "collective"
    if collective:
        assert not joint
        W = 2500.0
    if callable(W):
        W = W(t)
    basis = dict(zip(s, np.eye(len(s))))
    base = s.replace("R", "")
    p = {}
    if base:
        ix = [s.index(k) for k in base]
        for k, (v, x) in solids(base, a, mu[ix], t).items():
            p[k] = (v, x @ np.eye(len(s))[ix])
    if "R" in s:
        d = drives(s, a, mu, t)
        p["R"] = (d["R"], basis["R"])
        for k in base:
            if k == "L":
                p["LR"] = (d["LR"], (basis["L"] + basis["R"]) / 2)
            elif k == "N":
                if a == "Cl":
                    for i, j, pen, cap in [
                        ("N", "R", 31027.0, 0.02),
                        ("R", "N", 18325.0, 0.07),
                    ]:
                        v, y = solid_max(d[i], d[j] - pen, t, 0.0, 0.0, cap)
                        p[i + "+" + j] = (v, (1 - y) * basis[i] + y * basis[j])
            else:
                w = {
                    ("K", "F"): W,
                    ("K", "Cl"): 1500.0,
                    ("C", "F"): 2000.0,
                    ("C", "Cl"): 2500.0,
                }[k, a]
                g = d[k] - (max(0.0, trans(t)) if k == "C" and a == "Cl" else 0.0)
                if collective and k == "K" and a == "F":
                    assert 450 <= t <= 1550
                    c = 16 * R * np.log(1.5) * (t - 1098)

                    def first(y):
                        return (
                            g
                            - d["R"]
                            + R * t * np.log(y / (1 - y))
                            + (1 - 2 * y) * (w + 2 * c * y * (1 - y))
                        )

                    y = brentq(first, 1e-15, 1 - 1e-15)
                    z = y * (1 - y)
                    v = (
                        (1 - y) * g
                        + y * d["R"]
                        - R * t * ((1 - y) * np.log1p(-y) + y * np.log(y))
                        - z * (w + c * z)
                    )
                else:
                    v, y = solid_max(g, d["R"], t, w, 0.0)
                p[k + "+R"] = (v, (1 - y) * basis[k] + y * basis["R"])
    if joint and s == "NKR" and a == "F":
        host, Y = p["NK"]
        val, v = solid_max(host, p["R"][0], t, W, 0.0)
        p["joint"] = (val, (1 - v) * Y + v * basis["R"])
    return p


def envelope(s, a, b, t, W=2500.0, joint=False):
    # Dual cutting planes. The chemical potentials support every solid.
    cuts = []

    def add(label, mu, v, y):
        cuts.append((label, y, mu @ y - v))

    zero = np.zeros(len(s))
    for k, (v, y) in states(s, a, zero, t, W, joint).items():
        add(k, zero, v, y)
    for _ in range(65):
        A = np.array([c[1] for c in cuts])
        g = np.array([c[2] for c in cuts])
        lp = linprog(
            -b,
            A_ub=A,
            b_ub=g,
            bounds=(None, None),
            method="highs",
            options={
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        if not lp.success:
            raise RuntimeError(lp.message)
        mu = lp.x
        st = states(s, a, mu, t, W, joint)
        gap = max(v for v, y in st.values())
        if gap < 2e-5:
            weights = -lp.ineqlin.marginals
            assert abs(weights @ A - b).max() < 1e-6
            active = [(k, w, y) for (k, y, _), w in zip(cuts, weights) if w > 1e-8]
            return mu, active, gap
        for k, (v, y) in st.items():
            if v > 1e-5:
                add(k, mu, v, y)
    raise ValueError("cutting planes failed")


def liquid(s, a, mu, t, guess):
    def residual(z):
        x = softmax(np.r_[z, 0.0])
        d = (MODEL(s, a, x, t) - mu) / (R * t)
        return d[:-1] - d[-1]

    z = np.log(guess[:-1] / guess[-1])
    fit = root(residual, z)
    assert max(abs(residual(fit.x))) < 1e-7
    x = softmax(np.r_[fit.x, 0.0])
    return x, x @ (MODEL(s, a, x, t) - mu)


def solidus(s, a, b, W=2500.0, joint=False):
    @lru_cache(None)
    def gap(t):
        support, active, tol = envelope(s, a, b, t, W, joint)
        x, g = liquid(s, a, support, t, b)
        return g, x, active, tol, support

    def fun(t):
        return gap(t)[0]

    high = upper(MODEL, s, a, b)[0] + 35
    t = brentq(fun, max(360, high - 300), high, xtol=1e-7)
    g, x, active, tol, support = gap(t)
    assert abs(g) < 0.002
    # Adjacent supporting planes can bracket the same true solution composition.
    tags = sorted(set(k for k, w, y in active))
    for k in tags:
        ys = np.array([y for name, w, y in active if name == k])
        assert np.max(np.ptp(ys, axis=0)) < 0.002, (s, t, tags, ys)
    mass = np.array([sum(w for name, w, y in active if name == k) for k in tags])
    n = len(b)

    def unpack(z):
        x = softmax(np.r_[z[: n - 1], 0.0])
        t = z[n - 1] * 1000.0
        w = z[n:]
        st = states(s, a, MODEL(s, a, x, t), t, W, joint)
        return x, t, w, st

    def residual(z):
        x, t, w, st = unpack(z)
        return np.r_[
            [st[k][0] / (R * t) for k in tags],
            w @ np.array([st[k][1] for k in tags]) - b,
        ]

    fit = root(residual, np.r_[np.log(x[:-1] / x[-1]), t / 1000.0, mass], tol=1e-10)
    x, t, w, st = unpack(fit.x)
    assert max(abs(residual(fit.x))) < 1e-8 and min(w) > -1e-7
    assert max(v for v, y in st.values()) < 0.0001
    assert fun(t - 0.1) > 0 > fun(t + 0.1)
    return t, x, [(k, u, st[k][1]) for k, u in zip(tags, w)], tol


def onset(i, W=2500.0, joint=False):
    q = DATA[i]
    return solidus(q.s, q.a, np.array(q.x), W, joint)


def highT(s, a, b, W=2500.0, joint=False):
    def drive(t):
        return max(
            (v, k) for k, (v, y) in states(s, a, MODEL(s, a, b, t), t, W, joint).items()
        )

    t = brentq(lambda t: drive(t)[0], 450 if W == "collective" else 400, 1550)
    return t, drive(t)[1]

"""Finite test for an unknown tie on a pure-solid saturation surface."""

from functools import lru_cache
from interval import I, IR, OUT, N, log, exp, sqrt, down, up, iv, dec
import pandas as pd
import numpy as np
from stress import raw, bounds
from pathbound import window
from thermal import build, trial, TemporaryDirectory

T = "868.98"
m = I(".283")
M = I("1.641")


def excess(x, H, m, M, parts=1):
    # Use normalized a in [0,1], b complementary, so that Ma+mb=H.
    # If a or b negative then the desired bound is positive anyway.
    u = H.b
    out = []
    for i in range(parts):
        f = I([i, i + 1]) / parts
        p = (f * (1 - f)).b if i * 2 >= parts or (i + 1) * 2 <= parts else I(".25")
        if i * 2 >= parts:
            p = I(i) * (parts - i) / parts**2
        if (i + 1) * 2 <= parts:
            p = I(i + 1) * (parts - i - 1) / parts**2
        r = u * (f / M + (1 - f) / m).b
        assert x * exp(r) < 1
        # sinhc(a/2)*sinhc(b/2) <= cosh((a+b)/2)
        out.append(
            (x / (1 - x) / (1 - x * exp(r)) * u * u / (m * M) * p * (1 + exp(r)) / 2).b
        )
    return max(out)


def increase(c, d, L):
    # Upper root for ratio of the conditional mass on a binary face.
    a = c.a
    b = d.b
    z = (a + b + L + sqrt((a - b) ** 2 + 2 * L * (a + b - 2 * a * b) + L**2)) / (
        2 * a * (1 + L)
    )
    return z


def one(x, c, v, loss, r, parts=4, m=m, M=M, T=T):
    L = excess(x, loss[0], m, M, parts)
    shift = -x * loss[0] / (1 - x)
    values = []
    for j, (u, w) in enumerate([(c, v), (1 - c, 1 - v)], 1):
        z = increase(u, w, L)
        values.append(r[j] - loss[j] + shift + m * log(w / u) + (M - m) * log(z))
    h = -24770 / (IR * I(T))
    # At r_N=0, the optimized K-rich drive is negative iff r_K<log(1-e^h).
    assert exp(h) < I(".05")
    K = values[0] - log(1 - exp(h))
    # Free Cs-rich solution over both K and Cs is an upper bound on capped.
    C = log(exp(values[1]) + exp(values[0] - 10448 / (IR * I(T))))
    return dict(K=up(K), Cs=up(C), L=up(L), H_N_low=down(loss[0]), H_N_high=up(loss[0]))


def grid(shift, px, axes, parts=4):
    z, v, t = window(shift, px, axes)
    assert t - 10 > I(T) and t + 10 < 896
    starts = [
        833,
        837,
        841,
        845,
        847,
        849,
        850,
        851,
        851.5,
        852,
        852.25,
        852.5,
        852.75,
        853,
        853.15,
    ]
    rows = []
    for p, q in zip(starts, starts[1:]):
        # All three liquid transfer enthalpies at x are positive over this range.
        # The plane r_K,r_Cs decreases with Te. Enclose it independently.
        te = I([str(p), str(q)])
        a = exp(-24770 / (IR * te))
        b = (1 - a) * exp(-10448 / (IR * te))
        assert a < I(".05") and b < I(".25")
        r = [I(0), log(1 - a), log(1 - b)]
        for i in range(5):
            x = I(".22") + I(str(shift)) * I([2 * i - 5, 2 * i - 3]) / 5
            for j in range(4):
                c = z.a + (z.b - z.a) * I([j, j + 1]) / 4
                feed = [x, (1 - x) * c, (1 - x) * (1 - c)]
                lower, upper = [raw(feed, str(val), T) for val in [q, p]]
                loss = [I([u.a, w.b]) for u, w in zip(lower, upper)]
                v0 = one(x, c, v, loss, r, parts)
                rows.append(dict(lo=p, hi=q, ix=i, iz=j, **v0))
    return pd.DataFrame(rows)


def numerical():
    # Independent maximization of the K increment using the two original constraints.
    from scipy.optimize import minimize

    rng = np.random.default_rng(649)
    err = []
    for k in range(100):
        x, c, d = rng.uniform([0.15, 0.2, 0.2], [0.35, 0.7, 0.7])
        a, b = rng.uniform([0.005, 0.005], [0.1, 0.2])
        y = x * np.exp(a + b)
        u = (1 - x) / (1 - x * np.exp(a))
        v = (1 - y) / (1 - x * np.exp(b))
        L = 1 / (u * v) - 1
        exact = np.log(float(increase(dec(c), dec(d), dec(L)).mid) / u)

        def f(p):
            return 1 - u * np.array([c, 1 - c]) @ np.exp(p)

        def g(p):
            return 1 - v * np.array([d, 1 - d]) @ np.exp(-p)

        start = 0.5 * np.log(np.array([d / c, (1 - d) / (1 - c)]) * v / u)
        res = minimize(
            lambda p: -p[0],
            start,
            method="SLSQP",
            constraints=[{"type": "ineq", "fun": f}, {"type": "ineq", "fun": g}],
            options={"ftol": 1e-13},
        )
        err.append(abs(exact + res.fun))
    assert max(err) < 1e-7
    return max(err)


def run():
    print("conditional support check", numerical())
    with TemporaryDirectory() as tmp:
        exe = build(tmp)
        res = [
            trial(exe, N, float(T) - 1e-7, float(T) + 1e-7, 937.671568627451, b)
            for b in (-0.0169, 0.0409)
        ]
        assert all(r["success"] == 1 for r in res)
    pd.DataFrame(res).to_csv(OUT / "section_thermal.csv", index=False)
    f = grid(0.005, 2, 2, parts=10)
    assert max(f.K) < 0 and max(f.Cs) < 0 and min(f.H_N_low) > 0
    print(f.groupby("lo")[["K", "Cs", "L", "H_N_high"]].max().round(8))
    z, v, t = window(0.005, 2, 2)
    n = I(".42")
    y = [[n, (1 - n) * j, (1 - n) * (1 - j)] for j in (v.a, v.b)]
    checks = []
    for i in range(10):
        x = I([215 + i, 216 + i]) / 1000
        feed = [
            [a, (1 - a) * j, (1 - a) * (1 - j)] for a in (x.a, x.b) for j in (z.a, z.b)
        ]
        rev = bounds(y, feed)[0]
        gain = m * log(n / x) - (M - m) * rev
        slack = gain - I(float(f.H_N_high.max()))
        assert slack > 0
        checks.append(
            dict(i=i, reverse=up(rev), gain=down(gain), minimum_N_drive=down(slack))
        )
    pd.DataFrame(checks).to_csv(OUT / "section_N.csv", index=False)
    f.to_csv(OUT / "section_slack.csv", index=False)


if __name__ == "__main__":
    run()

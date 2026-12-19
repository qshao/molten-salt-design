"""Curvature exclusion from two first-melting windows on the same tie family."""

from interval import (
    I,
    IR,
    OUT,
    N,
    log,
    exp,
    down,
    up,
    diff,
    mix,
    plus,
    minus,
    standards,
    dec,
)
from base import MODELS, R, d
import numpy as np
import pandas as pd
from itertools import product


def reads(px, py, stress):
    # 10c: independently shift center and each calibration point by stress pixels.
    a = 2 * I(stress) * I([-1, 1])
    v = 1 - (dec(px) - I("141.5") + a) / (841 * I(".58"))
    temp = 800 + 300 * (I("1053.5") - dec(py) + a) / I("366.5")
    return v, temp


def binary(model, t, x):
    h = I(x)
    y = [h, 1 - h]
    if model == "study38":
        p = mix("NC", y, t)
    else:
        assert model == "SP"
        g = h * (1 - h) * (955 + 2718 * h)
        slope = (1 - 2 * h) * (955 + 2718 * h) + 2718 * h * (1 - h)
        p = [
            log(h) + (g + (1 - h) * slope) / (IR * t),
            log(1 - h) + (g - h * slope) / (IR * t),
        ]
    r = plus(p, diff("NC", t))
    T = float(t.mid)
    z = (
        MODELS[model]("NC", "F", np.array([float(i.mid) for i in y]), T) / (R * T)
        + d(N, T)[[0, 2]]
    )
    assert max(abs(np.array([down(v) for v in r]) - z)) < 1e-10
    assert r[0] > 0
    return r


def check(a, b, m, s):
    # Solid tangents at a,b on the K-in-Cs solution. Binary Cs residual >=s.
    p = I(1) / m
    return (
        exp((s - log(1 - a)) * p)
        - 1
        - (1 - ((1 - b) / (1 - a)) ** p) / ((b / a) ** p - 1)
    )


def scenario(stress):
    a, t1 = reads(602, 1031.5, stress)
    b, t2 = reads(565, 992.5, stress)
    t = I("831.3") if stress else I("828.01")
    assert t1 + 10 < t < t2 - 10
    u = exp(-24770 / (IR * t))
    z = (1 - u) * exp(-10448 / (IR * t))
    assert u < I(".05") and 0 < a and a < b and b < z < I(".25")
    return a, b, t


def prove(stress, s, M, n=2500):
    # R=(1-((1-b)/(1-a))^p)/((b/a)^p-1) is increasing in b for p<1,
    # by the ratio of derivatives. In a use interval subdivision.
    a, b, t = scenario(stress)
    m = dec(M)
    if stress:
        v = [check(a.a + (a.b - a.a) * I([i, i + 1]) / n, b.b, m, s) for i in range(n)]
    else:
        v = [check(a, b, m, s)]
    res = min(map(down, v))
    assert res > 0, (M, res, stress)
    return dict(
        stress=stress,
        T=float(t.mid),
        amax=up(a),
        bmax=up(b),
        Cs_min=down(s),
        M=M,
        slack=res,
        cells=len(v),
    )


def heat(t, te, B):
    # At a binary two-pure eutectic both liquid residuals are zero.
    # A positive transfer h on cooling guarantees Na and Cs residual increases.
    for _, a, _, c, e, k0 in standards("NC"):
        assert (
            -2 * c * 905 - e > 0 and k0 <= 0 and a - c * t * t - e * t + 2 * k0 / t > B
        )
    r = minus(diff("NC", t), diff("NC", te))
    q = [z - B * (1 / t - 1 / te) / IR for z in r]
    assert min(q) > 0
    return q[1]


def run():
    summary = []
    for stress, model, x, M in [
        (0, "study38", ".182488", 4.05),
        (0, "SP", ".183666", 3.75),
        (2, "study38", ".185116", 3.625),
        (2, "SP", ".186653", 3.345),
    ]:
        _, _, t = scenario(stress)
        s = binary(model, t, x)[1]
        summary.append(dict(model=model, x=x, **prove(stress, s, M)))
    for te, B, M in [
        (881.15, 5000, 2.25),
        (881.15, 10000, 1.85),
        (873, 5000, 2.05),
        (873, 10000, 1.71),
        (867.5, 10000, 1.62),
    ]:
        _, _, t = scenario(2)
        s = heat(t, dec(te), B)
        summary.append(dict(model="heat", Te=te, B=B, **prove(2, s, M)))
    f = pd.DataFrame(summary)
    print(f.round(7).to_string(index=False))
    f.to_csv(OUT / "dry.csv", index=False)


if __name__ == "__main__":
    run()

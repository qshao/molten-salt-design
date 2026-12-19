"""Tangent bound along the host-CsF line and fixed geometric controls."""

from dataclasses import replace
from itertools import product
from scipy.optimize import brentq
from scipy.special import xlogy
import numpy as np
from base28 import R, save, metrics
from pathscores import MAIN, groups, controls4
from vapor28 import feed, infer, U, P, W, T, pure
from plane28 import plane, standard, stress, excess, T3, T4
from path28 import fields
from competition import highest
from quaternary import four
from grids28 import grid
from assembly import MASS

HOST_MASS = feed(0) @ MASS[[0, 1, 2, 4]]
XWT = 0.1 * HOST_MASS / (0.1 * HOST_MASS + 0.9 * MASS[4])
INL_LO = 651.75
INL_HI = 726.05
FRACTIONS = np.unique(np.r_[np.arange(1, 1000) / 1000, XWT])
RANK = "large:optical:12x2"


def limit(z, a, scale):
    # Upper support at all compositions iff a log partition function is <= 0.
    return -scale * np.log(1.0 - (1 - z) * np.exp(-a / scale)) + scale * np.log(z)


def needed(z, a, b, t):
    if a < 0:
        return np.inf
    if b >= 0:
        return 0.0
    if (1 - z) * a + z * b <= 0:
        return np.inf
    return brentq(lambda k: limit(z, a, k * R * t) - b, 0.00001, 1.0e4)


def tangent(c, t, z=U):
    x = feed(np.array([0.0, z]))
    v = c.model.build(x)
    u = standard(c, t) - plane(c, t)[0]
    y = x @ u + R * t * xlogy(x, x).sum(axis=-1) + v.bulk(t)[0]
    q = v.partials(t)[0, 1, -1]
    q0 = v.partials(T)[0, 1, -1]
    h = (q - t / T * q0) / (1 - t / T)
    b = q + u[-1] + R * t * np.log(z)
    a = (y[1] - z * b) / (1 - z)
    assert a <= y[0]
    return y[0], y[1], a, b, u[-1], q0, q, h


def path(c, t):
    x = feed(FRACTIONS)
    m = c.model
    b = m.build(x, True)
    d = feed(1.0) - feed(0.0)
    k = np.einsum("i...,i...kl->...kl", fields(m, t)[0], b.hess) + b.chain.calc(t)[2]
    h = 1 + FRACTIONS * (1 - FRACTIONS) * (d @ k @ d) / (R * t)
    e = (
        b.bulk(t)[0]
        + x @ (standard(c, t) - plane(c, t)[0])
        + R * t * xlogy(x, x).sum(axis=1)
    )
    return h, e, b.curvature(t)


def vapor(c):
    m = c.model
    x = feed(FRACTIONS)
    b = m.build(x, True)
    mu = b.partials(T)[0, :, -1]
    a = FRACTIONS * np.exp(mu / (R * T))
    v, w = pure(T)
    return mu, a, v * a + 2 * w * a * a, b.curvature(T)


def cases():
    yield "off"
    yield "born"
    for n, j in product(("6", "8", "12", "shell"), (1, 2, 3)):
        yield "large:optical:" + n + ("x" + str(j) if j != 1 else "")


def test(q):
    c = q.crust("LNKC")
    key = q.response
    score = four(q, "kohler")[0]
    z = {}
    for a, x, y, u, w in groups(q, "kohler"):
        z.setdefault(a, []).append((u - y) / w)
    mu, act, p, b = vapor(c)
    kap, e, h = path(c, 659.15)
    i = np.argmin(e)
    j = np.argmax(kap)
    _, a, _, s, _, u, t3 = controls4(q)
    _, _, zstar, req, _ = stress(c, 659.15, T3, 25000.0)
    e1 = excess(c.model, 659.15, np.array([zstar]))[1][0]
    # Include coarse full-simplex witnesses for low and high temperatures.
    x = grid(4, 20)
    v = c.model.build(x, True)
    w = np.arange(550.0, 1361.0, 20.0)[:, None]
    kg = v.curvature(w)
    g = c.prepare(x)(w).max(axis=-1)
    ka = np.min(np.where(g > 0, np.inf, kg))
    levels = np.sort(abs(np.concatenate(list(z.values()))))
    rms, _, _, top, peak = metrics(levels)
    res = [
        key,
        rms,
        peak,
        levels[-2],
        max(metrics(e)[0] for e in z.values()),
        s,
        u,
        t3,
        score[5],
        score[6],
        score[13],
        score[-3],
        highest(c.prepare(feed(XWT)), lo=550.0)[0],
        kap.min(),
        kap[j],
        FRACTIONS[j],
        e[i],
        FRACTIONS[i],
        h.min(),
        b.min(),
        kg.min(),
        ka,
        req,
        e1,
    ]
    raw = [[key, *v] for v in zip(FRACTIONS, mu, act, p, b, kap, e, h, strict=True)]
    return res, raw


def bounds():
    for name in ["off", "born", MAIN.response, RANK, "large:optical:shell"]:
        c = replace(MAIN, response=name).crust("LNKC")
        for t in [INL_LO, 659.15, T4, 663.95]:
            g0, g, a, b, u, mu0, mu, h = tangent(c, t)
            k = path(c, t)[0]
            for protocol, m in [
                ("piecewise", 2),
                ("piecewise", 1),
                ("piecewise", 0),
                ("first", 2),
                ("thesis", 0),
            ]:
                for i in [-1, 0, 1]:
                    gt = infer(P + i * W, protocol, m)[2]
                    d = u + R * t * np.log(U) + t / T * gt
                    z = d + (1 - t / T) * h
                    ratio = needed(U, g0, z, t)
                    cap = limit(U, g0, 2 * R * t)
                    zmin = a if np.isfinite(a) else np.nan
                    hmin = (cap - d) / (1 - t / T)
                    yield [
                        name,
                        t,
                        protocol,
                        m,
                        i,
                        gt,
                        mu0,
                        mu,
                        h,
                        g0,
                        g,
                        a,
                        b,
                        z,
                        ratio,
                        needed(U, zmin, b, t),
                        cap,
                        hmin,
                        k.max(),
                    ]


def main():
    rows, points = [], []
    for name in cases():
        r, a = test(replace(MAIN, response=name))
        rows.append(r)
        points.extend(a)
    save(
        "direction_scores",
        "response rms peak second group_peak worst10 worst70 ternary status low high10 p high_wt kmin kmax at min_gap at_gap min4 min4_900 simplex_min active_min required increment",
        rows,
    )
    save(
        "direction_curve",
        "response fraction mu_900 activity p curvature_min900 along659 gap659 curvature_min659",
        points,
    )
    save(
        "vapor_bound",
        "response T protocol dimer shift target model900 model_T Hbar gap_host gap_U intercept Cs target_Cs k_lower k_actual cap2 Hmin k_grid",
        bounds(),
    )


if __name__ == "__main__":
    main()

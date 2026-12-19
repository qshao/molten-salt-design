"""Direct binary comparisons. x is always LiF. Absolute molar excess functions."""

import numpy as np
from scipy.optimize import brentq, root
from base import p, R, TB, HOT, BASE, T, A, phase, mixing, save, contrast
from network import solve
from coupled import Fluid, fit
from functools import lru_cache


def base_excess(x, t):
    k = 1 - x
    b = -19251 - 1205 * k + 4732 * k * k
    s = -1.375 - 3.146 * x
    db = 1205 - 9464 * k
    ds = -3.146
    v = x * k
    return np.array(
        [
            v * (b - t * s),
            v * b,
            0.0,
            (1 - 2 * x) * (b - t * s) + v * (db - t * ds),
            -2 * (b - t * s) + 2 * (1 - 2 * x) * (db - t * ds) + 9464 * v,
        ]
    )


def pair(x):
    return np.array([x * (1 - x), 1 - 2 * x, -2.0])


def partial(g, x):
    return g[0] + np.array([1 - x, -x]) * g[3]


def drive(fn, x, t):
    mu = np.log([x, 1 - x]) + (p.f.fusion(t)[[0, 2]] + partial(fn(x, t), x)) / (R * t)
    # Use same dilute solid-solution convention as binary reference. Na is absent.
    return mu


def liquidus(fn, x):
    return brentq(lambda t: max(drive(fn, x, t)), 650.0, 1320.0)


def eutectic(fn):
    sol = root(lambda y: drive(fn, *y), [0.51, 765.0])
    assert sol.success and max(abs(sol.fun)) < 1.0e-7
    return sol.x


def ref_model(name, dh=0.0, hot=HOT):
    if name == "inverse":
        from joint_test import Joint

        o = Joint("variance", hot=hot * 4)
    else:
        z, case, n = name
        (o,) = solve(z, case, n, hot=hot, dh=dh)

    def call(x, t):
        q = o.q(t)[1] * R * t
        h = o.h(t)[1]
        if name == "inverse":
            q += 4 * dh * (1 - t / TB)
            h += 4 * dh
        v, d, dd = pair(x)
        return base_excess(x, t) + np.array([v * q, v * h, v * o.cp(t)[1], d * q, dd * q])

    return call


class Binary:
    def __init__(self, model, par):
        self.model = model
        self.par = par

    @lru_cache(maxsize=256)
    def __call__(self, x, t):
        return self.model.evaluate(x, t, self.par)


def Hdata(t):
    return p.DATA.T if t == 1121 else mixing(t)


def score(fn):
    xphase, obs = phase(2)
    liq = np.array([liquidus(fn, x) for x in xphase])
    eq = eutectic(fn)
    he = lambda t: fn(0.5, t)[1]
    direct = BASE + A @ np.array([he(t) for t in T])
    pooled = (he(1083) - he(884)) / 199
    ans = [direct, pooled, contrast(he), *eq, *p.metrics(liq - obs)]
    for t in [1121, 1176, 1360]:
        k, h, u = Hdata(t)
        delta = np.array([fn(1 - v, t)[1] for v in k]) - h
        ans.extend([*p.metrics(delta), sum(abs(delta) <= u)])
    for k, a, b in [(0.25, 1158, 1344), (0.75, 1157, 1330)]:
        ans.append(
            (fn(1.0 - k, b)[1] - fn(1.0 - k, a)[1]) / (b - a)
            + (1 - k) * p.CP_PURE[0]
            + k * p.CP_PURE[2]
        )
    return ans


SCORES = "direct pooled contrast xLi_eutectic Teut phase_rms phase_max H1121_rms H1121_max H1121_in H1176_rms H1176_max H1176_in H1360_rms H1360_max H1360_in Cp25 Cp75"


def raw_table(name, fn):
    rows = []
    xp, obs = phase(2)
    for x, y in zip(xp, obs):
        pred = liquidus(fn, x)
        rows.append([name, "T", x, y, y, np.nan, pred, pred - y])
    for t in [1121, 1176, 1360]:
        for k, h, u in zip(*Hdata(t)):
            x = 1 - k
            pred = fn(x, t)[1]
            rows.append([name, "H", x, t, h, u, pred, pred - h])
    return rows


def run():
    rows = []
    points = []
    for label, spec in [("inverse", "inverse"), ("V51", (0, "V51", 2)), ("finite", (8, "V51", 1))]:
        f = ref_model(spec)
        rows.append([label, *[np.nan] * 7, *score(f)])
        points.extend(raw_table(label, f))
    for n in (0, 1, 2):
        for elastic in (0, 1):
            m = Fluid(n=n, elastic=elastic)
            (par,) = fit(m)
            f = Binary(m, par)
            label = f"local{n}_e{elastic}"
            rows.append(
                [
                    label,
                    *par,
                    f(0.5, TB)[6],
                    f(0.5, 1176)[6],
                    f(0.5, TB)[5],
                    f(0.5, 1176)[5],
                    *score(f),
                ]
            )
            points.extend(raw_table(label, f))
    save("binary_initial", "name E h J active_b active_1176 m_b m_1176 " + SCORES, rows)
    save(
        "binary_initial_residuals",
        "name property xLi T observed uncertainty prediction difference",
        points,
    )


if __name__ == "__main__":
    run()

"""Numerical solid-solution sensitivity with the B11 liquidus withheld."""

import numpy as np
from scipy.optimize import brentq
from .properties import Family, Form
from .scenarios import Example, gas
from .thermo import D, J
from .data import require, observations
from .metrics import scores


def psi(y, t, w):
    if y in (0, 1):
        return 0.0
    return y * np.log(y) + (1 - y) * np.log1p(-y) + w * y * (1 - y) / (gas * t)


def crystal(dr, t, w):
    # The favored basin has as its majority the larger-drive component.
    d = abs(dr[1] - dr[0])
    a = w / (gas * t)
    end = 0.5 * (1 - np.sqrt(1 - 2 / a)) if a > 2 else 0.5
    z = brentq(
        lambda z: np.log(z / (1 - z)) + a * (1 - 2 * z) + d, 1e-35, end, xtol=1e-26
    )
    y = 1 - z if dr[1] > dr[0] else z
    return max(dr) - z * d - psi(z, t, w), y


def solve(w, sign, seed, *, archive=None):
    train = {k: z for k, z in observations().items() if k != "B11"}
    f = Family(train=train)
    goal = f.dr(D(".4"), 0, 830).times(sign)
    low = {k: float(seed[k]) for k in train}
    # The initial lower cuts only require one possible crystal. Upper cuts
    # accumulate the most favorable competing compositions at the hot edge.
    upper = {k: [0.0, 1.0, low[k]] for k in train}
    for _ in range(18):
        rows = []
        for key, (x, t) in train.items():
            for sg, ys in [(1, upper[key]), (-1, [low[key]])]:
                for y in ys:
                    z = D(y)
                    r = f.dr(x, 0, t + sg * 2).times(1 - z) + f.dr(
                        x, 1, t + sg * 2
                    ).times(z)
                    rows.append(
                        (r + Form(-J(D(psi(y, float(t) + sg * 2, w))))).times(sg)
                    )
        f.rows = rows
        f.A = np.array([f.vector(r) for r in rows])
        f.b = np.array([-1e-6 - float(r.const.mid) for r in rows])
        lp = f.solve(goal, stable=True)
        require(lp.success, lp.message)
        e = Example(f, lp.x)
        err = []

        def eq(x, t):
            return crystal(e.drive(x, t), t, w)

        for key, (x, t) in train.items():
            x, t = map(float, (x, t))
            a, y = eq(x, t + 2)
            b, low[key] = eq(x, t - 2)
            upper[key].append(y)
            err.extend([a, -b])
        if max(err) < 0:
            break
    require(max(err) < 0, "hot and cold envelope signs")

    def temp(x):
        return brentq(lambda t: eq(x, t)[0], 600, 1100)

    trainerr = [temp(float(x)) - float(t) for x, t in train.values()]
    require(max(map(abs, trainerr)) < 2, "regular fit")
    tx = temp(0.4)
    if tx > 830:
        xl = brentq(lambda x: eq(x, 830)[0], 0.4, 0.5)
        y = eq(xl, 830)[1]
        fs = (xl - 0.4) / (xl - y)
    else:
        xl, y, fs = 0.4, None, 0.0
    # Sample the direction and branch ordering independently.
    xe = brentq(lambda x: np.diff(e.drive(x, temp(x)))[0], 0.55, 0.61)
    grid = np.linspace(0.001, 0.999, 501)
    ts = np.array([temp(x) for x in grid])
    require(
        all(np.diff(ts[grid < xe]) < 0) and all(np.diff(ts[grid > xe]) > 0),
        "unphysical turn",
    )
    if archive is not None:
        archive.append(dict(W=w, sign=sign, knots=e.grid.tolist(), k=e.k[0].tolist()))
    return dict(
        W=w,
        sign=sign,
        liquidus=tx,
        xe=xe,
        te=temp(xe),
        xl=xl,
        y=y,
        solid=fs,
        **scores(trainerr),
    )

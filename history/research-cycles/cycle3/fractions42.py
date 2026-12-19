"""Isothermal liquid/crystal fractions. Independent phase competition checks."""

import numpy as np
from scipy.optimize import root, least_squares
from itertools import combinations
from context42 import OUT, save, R, fmt
from chloride_phase42 import pure, MODELS
from lattice42 import solid_mu, wells, grid, vector, last
from coex42 import start, encode, decode
from path42 import records
from shared42 import binary_start
import network42  # noqa:F401


def temperature(name, s, b, W, t):
    law = MODELS[name]
    u, y = last(name, s, b, W)
    if s == "LK":
        low, x = binary_start(name, s, b, W)
    else:
        z = start(name, W, b)
        low = z["t"]
        x = z["x"]
    if t >= u - 1e-7:
        return dict(
            upper=u,
            lower=low,
            liq=1.0,
            phase="liquid",
            gap=0.0,
            x=fmt(b),
            w="",
            y="",
            err=0.0,
        )
    if t <= low + 1e-7:
        return dict(
            upper=u,
            lower=low,
            liq=0.0,
            phase="solid",
            gap=0.0,
            x="",
            w="",
            y="",
            err=0.0,
        )
    if s == "LK":
        from lattice42 import solid42
        from scipy.optimize import brentq

        def diff(a):
            v = np.array([a, 1 - a])
            return solid42(s, law(s, "Cl", v, t) + pure(s, t), t, W)

        c = brentq(lambda v: diff(v)[0], *sorted([x[0], b[0]]))
        g, r = diff(c)
        w = (c - b[0]) / (c - r[0])
        assert 0 < w < 1
        return dict(
            upper=u,
            lower=low,
            liq=1 - w,
            phase="one",
            gap=g,
            x=fmt([c, 1 - c]),
            w=fmt([w]),
            y=fmt(r),
            err=abs(g),
        )
    v = (t - low) / (u - low)
    init = (1 - v) * x + v * b
    Y = z["Y"]
    sets = [[y]]
    for n in [1, 2]:
        sets.extend(list(q) for q in combinations(Y, n))
    # An initial solid at the last melting boundary may change continuously.
    sets.extend([[y, q] for q in Y])
    from coex42 import seed

    stage = [(init, Z, None) for Z in sets]
    alt = [seed(W, k) for k in ["L", "N", "K"]]
    for z1 in [x, 0.5 * (x + b)]:
        for m in [1, 2]:
            for Z in combinations(alt, m):
                stage.append((z1, list(Z), "solve"))
    for initial, Z, init_w in stage:
        k = len(Z)

        def parse(q):
            return (
                decode(q[:2]),
                np.array([decode(a) for a in q[2 : 2 + 2 * k].reshape(k, 2)]),
                q[-k:],
            )

        def f(q):
            xx, yy, w = parse(q)
            if min(xx) < 1.0e-10 or yy.min() < 1e-40:
                return np.full(len(q), 1.0e3)
            d = law(s, "Cl", xx, t) + pure(s, t)
            dc = np.r_[tuple((solid_mu(p, t, W) - d) / (R * t) for p in yy)]
            return np.r_[dc, (xx * (1 - sum(w)) + w @ yy - b)[:2]]

        w0 = np.full(k, (1 - v) / k)
        if init_w:
            w0 = np.linalg.lstsq((np.array(Z) - initial).T, b - initial, rcond=None)[0]
        q0 = np.r_[encode(initial), *[encode(r) for r in Z], w0]
        a = root(f, q0, tol=1.0e-11)
        e = max(abs(f(a.x)))
        if e > 1.0e-7 and init_w:
            a = least_squares(f, q0, ftol=1e-12, gtol=1e-12, xtol=1e-12, max_nfev=60)
            e = max(abs(f(a.x)))
        if e > 1.0e-7:
            continue
        xx, yy, w = parse(a.x)
        if min(w) < -1e-6 or sum(w) > 1 + 1e-6:
            continue
        if k == 2 and max(abs(yy[0] - yy[1])) < 1.0e-6:
            continue
        d = law(s, "Cl", xx, t) + pure(s, t)
        gap = wells(d, t, W, 300)[0][0]
        if gap > 1.0e-4:
            continue
        assert vector(grid(1500), d, t, W).max() < 1.0e-4
        return dict(
            upper=u,
            lower=low,
            liq=1 - sum(w),
            phase=str(k),
            gap=gap,
            x=fmt(xx),
            w=fmt(w),
            y="|".join(fmt(p) for p in yy),
            err=e,
        )
    raise ValueError((name, s, b, t, W))


def task(job):
    name, W = job
    out = []
    for i, s, x, h, t, c in records():
        if i.startswith("Ding"):
            probe = {"onset": h, "onset+3": h + 3.0}
            if i in ["Ding0", "Ding5", "Ding9"]:
                probe.update(
                    {
                        f"photo_{j}": v + 273.15
                        for j, v in enumerate([358.71, 360.68, 363.27])
                    }
                )
            else:
                probe.update({"photo_d": 643.17, "cool_secondary": c[1]})
        elif i.startswith("LuT"):
            probe = {"onset": h, "onset+3": h + 3}
            if t is not None:
                probe["upper"] = t
        else:
            continue
        for tag, t0 in probe.items():
            data = temperature(name, s, x, W, t0)
            out.append(dict(name=name, W=W, id=i, event=tag, T=t0, feed=fmt(x), **data))
    return out


def main():
    import multiprocessing as mp

    jobs = [
        (name, W)
        for name in ["full1", "full0", "38", "SP", "odd1", "freeze1", "thermal1"]
        for W in [24700, 100000]
    ]
    with mp.Pool(4) as pool:
        tab = [r for p in pool.map(task, jobs) for r in p]
    save(OUT / "fractions.csv", tab)
    print(len(tab))


if __name__ == "__main__":
    main()

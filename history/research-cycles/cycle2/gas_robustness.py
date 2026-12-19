"""Temperature and gas energy dependence of two-signal vapor certificates."""

from functools import lru_cache
from itertools import product
import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq
from scipy.integrate import quad
from context41 import R, save, OUT, read
from pressure_dual import (
    TE,
    HEAT,
    CPL,
    MASS,
    X,
    ss_correction,
    solve,
    certify,
    compute,
    total,
    BASE,
)
from mixed_vapor import exchange
from vapor_ratio import g


@lru_cache(None)
def gl(t):
    return np.array([g(n, t) for n in (23, 35, 19)])


@lru_cache(None)
def start():
    gs = []
    hs = []
    for n in (23, 35, 19):
        recs = [
            list(map(float, list(r.values())[1:]))
            for r in read(BASE / "janaf.csv")
            if r["table"] == f"F-{n:03d}"
        ]
        v = np.array(recs)
        (i,) = np.flatnonzero(np.diff(v[:, 0]) == 0)
        t, cp, s, h, h0 = v[: i + 1].T
        f = CubicHermiteSpline(t, h + h0 - t * s, -s)
        gs.append(f(TE))
        hs.append(f(TE) - TE * f(TE, 1))
    return X @ gs, X @ hs


def anchor(t, cp="assessment", h="assessment", ss=True):
    """Fully JANAF-aligned start and pure liquid extrapolation."""
    le, c = ss_correction() if ss else (0.0, 0.0)

    def cp_l(u):
        return (
            69.822 + 0.000679 * u + 2137152 / u**2
            if CPL[cp] is None
            else CPL[cp] * MASS
        )

    value, err = quad(lambda u: cp_l(u) * (1 / u - 1 / t), TE, t)
    assert err < 1e-7
    gs, hs = start()
    return (
        R * t * le
        + t * (gs / TE - (hs + HEAT[h] + c) * (1 / TE - 1 / t) - value)
        - X @ gl(t)
    )


def run():
    r = compute()[-1]
    b = np.array([r["Li"], r["Na"]])
    rows = []
    for cp, h, ss in product(CPL, HEAT, [True, False]):
        rows.append(
            dict(
                cp=cp,
                h=h,
                ss=int(ss),
                aligned=anchor(1100, cp, h, ss),
                shomate=total(1100, cp, h, ss),
            )
        )
    save(OUT / "host_aligned.csv", rows)
    print("aligned main", anchor(1100), "lowest", min(z["aligned"] for z in rows))
    conds = [
        ("central", ("assessment", "assessment", True)),
        ("high", ("MDSC_high", "plus10", True)),
    ]
    tests = []
    limits = []
    for name, assumption in conds:
        for level in ["MP2", "printed"]:
            for factor in [1.0, 1.15]:

                def gap(t):
                    return anchor(t, *assumption) - solve(t, b * factor, level)[0]

                cut = brentq(gap, 1000.0, 1160.0)
                dt = 0.001
                slope = (gap(cut + dt) - gap(cut - dt)) / (2 * dt)
                limits.append(
                    dict(
                        name=name,
                        gas=level,
                        factor=factor,
                        crossing_K=cut,
                        delta=1100.0 - cut,
                        local_slope=slope,
                    )
                )
                for t in (1070, 1085, 1090, 1095, 1100, 1105, 1110, 1115):
                    v, a, d, _ = solve(t, b * factor, level)
                    cap, mass, weights = certify(t, b * factor, level, a, d)
                    assert abs(cap - v) < 1e-4
                    need = anchor(t, *assumption)
                    tests.append(
                        dict(
                            name=name,
                            gas=level,
                            factor=factor,
                            T=t,
                            upper=cap,
                            required=need,
                            difference=need - cap,
                            mass=mass,
                            weights=weights,
                        )
                    )
    save(OUT / "host_T.csv", tests)
    save(OUT / "host_crossings.csv", limits)
    print("exchange printed versus MP2", exchange(1100.0, "printed"), exchange(1100.0))


if __name__ == "__main__":
    run()

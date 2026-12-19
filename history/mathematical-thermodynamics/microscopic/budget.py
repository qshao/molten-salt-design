"""Necessary conditions for the induction-only model, with no chosen shell spectrum."""

import numpy as np
from scipy.optimize import brentq
from base import save, R, GB, H0, HOT, TB, L1, D1, D2, COLD, DS
from induction import SPEC, envelope
from itertools import product


def cap(bar, u, heat, T, c, hot=0.0, cold=0.0, high=1360.0):
    """Maximum possible (G(Tb)-H(T))/Tb. Heat is -H(T)>0.

    Optional positive secants in [T,high] and [884,1083] with Tb<884<1083<T.
    D=heat-E*u. The ordering energy gained between infinite T and T is D.
    dD/d(1/T) <= K=k*E**2. Partition D into D-L and L (hot measurement).
    Reverse packing within each available interval maximizes the entropy deficit.
    """
    if not (0 <= c <= 1 and u > 0 and heat > 0 and 0 <= hot and 0 <= cold):
        raise ValueError((c, u, heat, hot, cold))
    if hot == 0.0:
        high = T
    q = cold * (1083.0 - 884.0)
    l = hot * (high - T)
    r = heat - l
    k = envelope(bar, c) / (4 * R)
    if r <= 0:
        return -np.inf, np.nan, np.nan, np.nan
    # D-L<=K/high, L<=K*(1/T-1/high), Q<=K*(1/884-1/1083).
    e_min = max(
        2 * r / (u + np.sqrt(u * u + 4 * k * r / high)),
        np.sqrt(hot * T * high / k),
        np.sqrt(cold * 884.0 * 1083.0 / k),
    )
    e_max = r / u
    if e_min > e_max * (1 + 1e-13):
        return -np.inf, np.nan, e_min, e_max

    def derivative(e):
        return r * (r - u * e) + l * l + q * q - u * k * e**3 / high

    if derivative(e_min) <= 0:
        e = e_min
    elif derivative(e_max) >= 0:
        e = e_max
    else:
        e = brentq(derivative, e_min, e_max)
    s = (r - u * e) / high + l / T - ((r - u * e) ** 2 + l * l + q * q) / (2 * k * e * e)
    if q > 0:
        assert T > 1083
        s -= q * (1 / TB - 1 / 884)
    return s, e, e_min, e_max


def inputs(name):
    t, h, tb, gb, a, b, target, err, lo, hi, cold, ds = SPEC[name]
    bar = 3.55 if name == "K" else 3.4
    u = 1.5 * (bar - 1.5) / bar
    return bar, u, -h, t, tb, gb


def threshold(name, dh=0.0, hot=0.0, cold=0.0):
    bar, u, M, t, tb, gb = inputs(name)
    s = (gb + M - dh) / tb

    def f(c):
        return cap(bar, u, M - dh, t, c, hot, cold)[0] - s

    if f(1) < 0:
        return np.nan
    if f(0) >= 0:
        return 90.0
    # Bisection also handles a jump at the onset of a feasible energy interval.
    lo, hi = 0.0, 1.0
    for _ in range(56):
        m = (lo + hi) / 2
        if f(m) >= 0:
            hi = m
        else:
            lo = m
    return np.degrees(np.arccos(hi))


def run():
    rows = []
    for name in ["K", "Na"]:
        bar, u, M, t, tb, gb = inputs(name)
        cases = [("HG", 0.0, 0.0, 0.0)]
        if name == "K":
            cases.extend(
                [
                    ("hot", 0.0, HOT, 0.0),
                    ("both", 0.0, HOT, COLD),
                    ("cool_low", 0.0, HOT, COLD - DS),
                    ("interpolated", L1 - H0, HOT, COLD),
                ]
            )
        for label, dh, h, c in cases:
            aim = (gb + M - dh) / tb
            angle = threshold(name, dh, h, c)
            for theta in [90.0, 75.0, 60.0, 45.0, 0.0]:
                cos = 0.0 if theta == 90.0 else np.cos(np.radians(theta))
                s, e, low, high = cap(bar, u, M - dh, t, cos, h, c)
                deficit = aim - s if np.isfinite(s) else np.nan

                # A positive compensating energy adds to G and H equally.
                def relax(delta):
                    return cap(bar, u, M - dh + delta, t, cos, h, c)[0] >= aim

                lo, hi = 0.0, 30000.0
                assert relax(hi)
                for _ in range(60):
                    mid = (lo + hi) / 2
                    if relax(mid):
                        hi = mid
                    else:
                        lo = mid
                rows.append(
                    [name, label, theta, aim, s, e, low, high, angle, deficit, hi, int(aim <= s)]
                )
    save(
        "entropy_bounds",
        "salt constraints theta required maximum energy Emin Emax max_angle gap minimum_positive_H survives",
        rows,
    )
    grid = []
    for cold in [0.0, COLD - DS, COLD, COLD + DS]:
        for i, j in product(range(21), repeat=2):
            dh = (i - 10) / 10 * D1
            hot = HOT + ((j - 10) / 10 * D2 - dh) / 184
            theta = threshold("K", dh, hot, cold)
            grid.append([cold, i, j, dh, hot, (GB - H0 - dh) / TB, theta])
    save("entropy_grid", "cold i j dH hot target angle", grid)
    for cold in sorted(set(v[0] for v in grid)):
        a = np.array([v[-1] for v in grid if v[0] == cold])
        print(
            cold,
            np.nanmin(a),
            np.nanmax(a),
            sum(a >= 60),
            sum(a >= 75),
            sum(a >= 90),
            sum(np.isnan(a)),
        )


if __name__ == "__main__":
    run()

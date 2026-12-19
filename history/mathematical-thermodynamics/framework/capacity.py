"""Bounds on heat per formula unit in a fixed spectrum of n two-state units."""

from math import log, tanh
from scipy.optimize import brentq
from scipy.special import expit
import numpy as np

from liquid import Pair, R
from references import LI_K
from sharing import output

LO, HI = 884.0, 1083.0
VIB = Pair(0.0, modes=LI_K.modes)


def ceiling(d, lo=LO, hi=HI):
    """Point maximum and sharp secant maximum in units of R per d-state block."""
    if not isinstance(d, int) or d < 2 or not 0 < lo < hi:
        raise ValueError("Need at least two states and 0 < low < high")
    l = log(d - 1)
    y = brentq(lambda y: y - l - log((y + 2) / (y - 2)), 2 + 1e-10, 10 + l)
    a, b = 1 / lo, 1 / hi

    def derivative(e):
        return (
            1 / e
            + (a - b) / 2 / tanh((a - b) * e / 2)
            - a / 2 * tanh((a * e - l) / 2)
            - b / 2 * tanh((b * e - l) / 2)
        )

    gap = brentq(derivative, lo * 1e-6, hi * (10 + l))
    sec = gap * (expit(l - b * gap) - expit(l - a * gap)) / (hi - lo)
    return (y * y - 4) / 4, sec, gap


def drops():
    # Beilmann Table 3.3 as transcribed in ../ordering/matched.py
    t = np.array([884.5, 909.2, 934.1, 959.0, 983.9, 1008.8, 1033.6, 1058.5, 1083.2])
    h = np.array(
        [55401.02, 60203.97, 61230.67, 62609.14, 64637.25, 63934.57, 70087.33, 70369.88, 71022.81]
    )
    sd = np.array([1755.62, 3272.61, 3257.18, 4320.06, 4438.66, 3770.73, 6002.85, 4353.86, 2463.05])
    w = sd**-2
    centered = t - np.average(t, weights=w)
    coeff = w * centered / (w @ centered**2)
    slope = coeff @ h
    err = h - np.average(h, weights=w) - slope * centered
    scale = np.sqrt((w @ err**2) / ((len(t) - 2) * (w @ centered**2)))
    assert np.all(np.cumsum(coeff)[:-1] < 0)
    modes = coeff @ np.array([VIB.values(k)[1] for k in t])
    return slope - 68.074 - modes, scale, modes


def run():
    vib = (VIB.values(HI)[1] - VIB.values(LO)[1]) / (HI - LO)
    target = 7.6575 - vib
    direct, se, mode = drops()
    print("Pooled residual and scale, spectra", target, 1.0775, vib)
    print("Direct residual and scale, spectra", direct, se, mode)
    rows = []
    for n in range(1, 13):
        peak, sec, e = ceiling(2**n)
        cp = R * peak / n
        interval = R * sec / n
        rows.append(
            [
                n,
                cp,
                interval,
                e,
                max(0, target - interval),
                max(0, target - 1.0775 - interval),
                max(0, direct - cp),
                max(0, direct - se - cp),
            ]
        )
    output(
        "capacity",
        "n peak secant optimal_gap_K missing_pooled missing_pooled_low missing_direct missing_direct_low",
        rows,
    )


if __name__ == "__main__":
    run()

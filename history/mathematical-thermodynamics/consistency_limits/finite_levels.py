"""Necessary finite-level tests on an excess-heat decomposition.

An additive nonnegative heat contribution comes from independent domains with
temperature-independent enthalpy gaps and weights. The spectrum within each
domain is arbitrary. A joint spectrum is allowed if the entire domain satisfies
the span/weight limits. Nothing in thermodynamics forces an excess Cp to be
such a nonnegative sum.
"""

import numpy as np
from scipy.special import lambertw
from scipy.optimize import brentq
from base27 import CENTER, TEMPS, R, LI_K, CENTRAL, LK, save
from cages import GATES, geometry
from shape_tests import binary
from environment import order
from phase import edge
from caloric_bound import necessary

A, B, C = TEMPS
BETA1 = 1 / A - 1 / B
BETA2 = 1 / B - 1 / C
L1, L2 = np.log(B / A), np.log(C / B)
SCALE = (C - B) / (B - A)
BASE = C / A


def ratio(q, span=False):
    """Upper bound on early / late mean response."""
    if span:
        if q == 0:
            return BASE
        return SCALE * np.expm1(q * BETA1) / (-np.expm1(-q * BETA2))
    return SCALE * np.expm1((q + 1) * L1) / (-np.expm1(-(q + 1) * L2))


def floor(a, b):
    if b < 0 or (b == 0 and a > 0):
        return [np.nan, np.inf, np.inf, np.inf, np.inf]
    if a <= BASE * b:
        return [a / b if b > 0 else np.nan, 0.0, 0.0, 1.0, 0.0]
    w = brentq(lambda u: ratio(u) - a / b, 0.0, 1000.0)
    q = brentq(lambda u: ratio(u, True) - a / b, 0.0, 1.0e6)
    n = 1 + w * np.exp(w + 1)
    return [a / b, q * R / 1000.0, w, n, np.log2(n)]


def known():
    z = edge(0.0971, LK)
    band = [LI_K.values(t)[1] - order(t, CENTRAL)[1] for t in TEMPS]
    yield "none", np.zeros((2, 441))
    yield (
        "bands",
        np.tile((geometry(z)[2] * np.diff(band) / np.diff(TEMPS))[:, None], (1, 441)),
    )
    for n in ("fixed", "add", "trace", "dipole", "pair"):
        h = np.array([binary(z, float(t), GATES[n])[0].ravel() for t in TEMPS])
        yield n, np.diff(h, axis=0) / np.diff(TEMPS)[:, None]


def run():
    tests = []
    cross = []
    levels = []
    for s in [1.0, 1.05, 1.1, 1.2, 1.25, 1.4, 1.5, 1.55, 1.6, 1.65, 2.0]:
        for loss in [0, 50_000, 100_000]:
            for guard in [(0.0, 0.0, 0.0), (0.00035, 3.0, 2.0)]:
                early, late = necessary(s, s, s, loss=loss, guard=guard)[3:5]
                tests.append([s, loss, *guard, early, late, *floor(early, late)])
    for name, (e, later) in known():
        for s in [1.0, 1.25, 1.5]:
            early, late = necessary(s, s, s)[3:5]
            a, b = early - e, late - later
            central = floor(a[CENTER], b[CENTER])
            positive = (a > 0) & (b > 0)
            relax = min(a[positive] / b[positive]) if positive.any() else np.nan
            if np.any((a <= 0) & (b >= 0)):
                relax = 0.0
            cross.append(
                [
                    name,
                    s,
                    e.min(),
                    e[CENTER],
                    e.max(),
                    later.min(),
                    later[CENTER],
                    later.max(),
                    a[CENTER],
                    b[CENTER],
                    *central,
                    sum(b < 0),
                    sum((a <= 0) & (b >= 0)),
                    relax,
                    *floor(relax, 1.0)[1:],
                ]
            )
    for n in (2, 3, 4, 6, 8, 16, 64, 256, 512, 2**13, 3**13, 4**13, 2**32, 2**38):
        w = lambertw((n - 1) / np.e).real
        r = ratio(w)

        def gap(s):
            a, b = necessary(s, s, s)[3:5]
            return a - r * b

        a, b = necessary()[3:5]
        # If a constant background -D is present, the necessary condition
        # becomes a+D <= r(b+D). Solve for the minimum D.
        levels.append(
            [
                n,
                w,
                r,
                r * b,
                max(0, a / r - b),
                max(0, (a - r * b) / (r - 1)),
                0.0 if gap(0) <= 0 else brentq(gap, 0.0, 2.0),
            ]
        )
    out = " ratio min_kJ w min_weight binary_bits"
    save("levels_bound", "width loss dx dy db early late" + out, tests)
    save(
        "levels_controls",
        "base width e_low early e_high l_low late l_high need_early need_late"
        + out
        + " invalid_late no_need best_ratio best_kJ best_w best_weight best_bits",
        cross,
    )
    save(
        "levels_sizes",
        "weight w ratio max_early negative_late negative_flat width_needed",
        levels,
    )


if __name__ == "__main__":
    run()

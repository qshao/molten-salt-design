"""Tangent-plane and curvature tests with both heavy junctions prescribed."""

from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from base27 import save, R
from transfer_laws import drive, calculation
from invariant_test import KEYS, junction, SOLID


@lru_cache(None)
def end(j, i):
    return junction(j, i)


def entropy_at(j, key, i, delta):
    """Necessary change to G/T and its derivative for the two contacts."""
    x, t = end(j, i)
    t += delta
    f = drive(j, x, key)(t) / t
    slope = (f[i] - f[2]) / (0.5 - SOLID[i])
    return -f[i] - (SOLID[i] - x) * slope, slope


def imposed(j, key, moves, T):
    """Left and right Bregman gaps at common T, plus chord curvature proxy."""
    states = []
    for i in (1, 0):
        x, t = end(j, i)
        q, d = entropy_at(j, key, i, moves[i])
        f, _, _, gx, _ = calculation(j, x, key)(T)
        ideal = R * T * (x * np.log(x) + (1 - x) * np.log1p(-x))
        states.append([x, ideal + f + T * q, R * T * np.log(x / (1 - x)) + gx + T * d])
    (x, F, P), (y, G, Q) = states
    return G - F - (y - x) * P, F - G + (y - x) * Q, (Q - P) / (y - x)


def evaluate():
    shifts = []
    gaps = []
    for j in (3, 4):
        for key in ("old",) + KEYS:
            for delta in [0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 7.5, 10.0]:
                t, u = end(j, 1)[1] - delta, end(j, 0)[1] + delta
                tests = np.r_[t, u, np.linspace(732.9, 1360.0, 321)]
                left, r, c = imposed(j, key, [delta, -delta], tests)
                gaps.append(
                    [
                        j,
                        key,
                        delta,
                        t,
                        u,
                        left[0],
                        r[1],
                        left.min(),
                        r.min(),
                        c.min(),
                        tests[left.argmin()],
                        tests[r.argmin()],
                    ]
                )
            if j == 3 and key != "old":
                for m, n in [(1, -1), (1, 0), (0, -1)]:

                    def objective(delta):
                        t = end(j, 1)[1] + n * delta
                        return imposed(j, key, [m * delta, n * delta], t)[0]

                    if objective(0) < 0 and objective(30) > 0:
                        q = brentq(objective, 0, 30)
                        v = imposed(j, key, [m * q, n * q], end(j, 0)[1] + m * q)[1]
                        shifts.append([j, key, m, n, q, v])
    save(
        "contact_gaps",
        "j key offset Tl Tr left_at_Tl right_at_Tr left_min right_min min_secant T_left T_right",
        gaps,
    )
    save(
        "contact_threshold",
        "j key Li_direction other_direction limit_K opposite_gap",
        shifts,
    )


if __name__ == "__main__":
    evaluate()

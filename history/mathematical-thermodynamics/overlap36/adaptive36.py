"""Thermodynamic exclusions for arbitrary nonnegative adaptive selectors.

A supporting-plane test uses values of candidate Gibbs energies.
No estimation of weights, gradients or fitted liquid parameters.
"""

from dataclasses import replace
import multiprocessing as mp
import os
import numpy as np
from hull36 import members
from rubidium36 import drives
from ladder35 import R, save
from audit36 import DATA, KEY
from ten36 import VALID
from scipy.special import rel_entr

# Positive and negative secants on each ray, avoiding boundary singularities.
STEPS = np.unique(
    np.r_[np.geomspace(0.0001, 0.1, 9), np.linspace(0.12, 0.98, 12), 0.99999]
)
COUNTS = (3, 12, 18)
FRACTIONS = (0.0, 0.1)


def rays(q, t, sign, steps=STEPS):
    x = np.array(q.x)
    all_mu = np.array(list(members(q, t).values()))
    g0 = all_mu @ x
    bounds = np.full((len(COUNTS), len(FRACTIONS), len(x)), np.inf)
    for i, v in enumerate(np.eye(len(x)) - x):
        stop = 1.0 if sign > 0 else x[i] / (1 - x[i])
        for h in steps * stop:
            z = x + sign * h * v
            assert min(z) > 0
            g = np.array(list(members(replace(q, x=tuple(z)), t).values())) @ z
            div = R * t * rel_entr(z, x).sum()
            # sign*(mu_i-g0) <= [U(z)-g0-alpha*D(z||x)] / h
            for j, n in enumerate(COUNTS):
                # Coefficient sign-1/h <= 0 both ways. Use minimum at x.
                b = (sign - 1 / h) * g0[:n].min() + g[:n].max() / h
                for a, alpha in enumerate(FRACTIONS):
                    bounds[j, a, i] = min(bounds[j, a, i], b - alpha * div / h)
    return all_mu, sign * bounds


def row(i):
    q = DATA[i]
    result = []
    for sign in [1, -1]:
        t = q.t - 10 * sign
        mu, b = rays(q, t, sign)
        for j, n in enumerate(COUNTS):
            raw = mu[:n]
            # Alpha=0 adaptive bounds need contain every convex constituent.
            # Study 35 and SP have no continuous certificate, so check the
            # first three certified candidates when testing this property.
            assert np.min(sign * (b[j, 0] - raw[:3])) > -1.0e-4
            for a, alpha in enumerate(FRACTIONS):
                bound, phase = max(
                    (d, k) for k, d in drives(q.s, q.a, b[j, a], t).items()
                )
                result.append(
                    [
                        n,
                        alpha,
                        i,
                        KEY[i],
                        q.source,
                        q.t,
                        t,
                        sign,
                        phase,
                        bound,
                        int(sign * bound < -1e-4),
                        "/".join(map(str, b[j, a])),
                    ]
                )
    return result


def main():
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        rows = [r for v in pool.map(row, np.flatnonzero(VALID), chunksize=1) for r in v]
    save(
        "adaptive_points",
        "choices fraction id key source T trial sign phase bound excluded potentials",
        rows,
    )
    summary = []
    for n in COUNTS:
        for a in FRACTIONS:
            for group, size in [("all", 0), ("binary", 2), ("larger", 3)]:
                z = [
                    q
                    for q in rows
                    if q[0] == n
                    and q[1] == a
                    and (not size or min(3, len(DATA[q[2]].s)) == size)
                ]
                bad = [q for q in z if q[10]]
                assert len(set(q[2] for q in bad)) == len(bad)
                summary.append(
                    [
                        n,
                        a,
                        group,
                        len(z) // 2,
                        len(bad),
                        sum(q[7] > 0 for q in bad),
                        sum(q[7] < 0 for q in bad),
                        len({q[3] for q in bad}),
                        "/".join(str(q[2]) for q in bad),
                    ]
                )
    save(
        "adaptive_groups",
        "choices fraction group n excluded low high systems ids",
        summary,
    )


if __name__ == "__main__":
    main()

"""Offset-invariant comparisons and exact affine feasibility tests. No fitting."""

import numpy as np
from base27 import data, LK, CENTER, save
from phase import edge
from cages import GATES
from shape_tests import binary


def affine(x, r, w):
    """Which slope values leave a common intercept for every interval?"""
    i, j = np.where(x[None, :] > x[:, None])
    delta, width, dx = r[:, j] - r[:, i], w[i] + w[j], x[j] - x[i]
    lo = np.max((delta - width) / dx, axis=1)
    hi = np.min((delta + width) / dx, axis=1)
    return lo, hi


def main():
    cross, slopes = [], []
    for m in ("fixed", "add", "trace", "dipole"):
        obs = data()
        residuals = {}
        for t, (x, y, w) in obs.items():
            r = binary(edge(x, LK), float(t), GATES[m])[0] - y
            residuals[t] = r
            lo, hi = affine(x, r, w)
            for limit in (0, 370, 1870, np.inf):
                ok = np.maximum(lo, -limit) <= np.minimum(hi, limit)
                slopes.append(
                    [m, t, limit, lo[CENTER], hi[CENTER], int(ok[CENTER]), np.sum(ok)]
                )
        for t, u in ((1121, 1176), (1176, 1360), (1121, 1360)):
            x, y, w = obs[t]
            xx, v, b = obs[u]
            assert np.argmin(x) == len(x) - 1 and np.argmin(xx) == len(xx) - 1
            delta = residuals[u][:, -1] - residuals[t][:, -1]
            diff = v[-1] - y[-1]
            gap = abs(delta) - w[-1] - b[-1]
            cross.append(
                [
                    m,
                    t,
                    u,
                    x[-1],
                    xx[-1],
                    diff,
                    w[-1] + b[-1],
                    delta[CENTER] + diff,
                    gap.min(),
                    gap[CENTER],
                    gap.max(),
                    np.sum(gap <= 0),
                ]
            )
    save(
        "contrast_gap",
        "model T1 T2 x1 x2 observed_delta width predicted_delta min_signed_gap central_signed_gap max_signed_gap feasible",
        cross,
    )
    save(
        "affine_limits",
        "model T slope_limit central_low central_high central_feasible feasible",
        slopes,
    )


if __name__ == "__main__":
    main()

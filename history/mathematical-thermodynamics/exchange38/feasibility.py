"""Necessary solid constraints at the NaF-KF-RbF assignment."""

import numpy as np
from scipy.optimize import brentq
from core import DATA, save, R
from solids36 import HENRY


def boundary(t, xNa, xRb):
    # Pure NaF fixes Na in the K-rich (Na,K)F. v denotes Rb in (K,Rb)F.
    h, cap = HENRY["NK"][1:]
    u = np.exp(-h / (R * t))
    assert u < cap
    v = xRb / (1 - xNa)
    delta = np.log1p(-u)
    req = (delta - np.log1p(-v)) / v**2

    # Global mirror test of the tangent at v. If v > 1/2, 1-v must not be lower.
    def binodal(z):
        return np.log(z / (1 - z)) / (2 * z - 1)

    mir = binodal(v)

    # The value on the binodal increases monotonically on the Rb-rich side.
    def edge(z):
        return np.log1p(-z) + binodal(z) * z * z - delta

    z = brentq(edge, 0.501, 0.99999)
    w = R * t * binodal(z)
    max_v = brentq(lambda y: np.log1p(-y) + 2 * y * y - delta, 0, 0.999999)
    return dict(
        max_convex_v=max_v,
        max_convex_xRb=(1 - xNa) * max_v,
        T=t,
        u=u,
        min_v=v,
        delta_K=delta * R * t,
        W_needed_at_v=req * R * t,
        W_convex=2 * R * t,
        W_mirror=mir * R * t,
        v_binodal=z,
        W_binodal=w,
        bulk_max_ideal=(1 - xNa) * u,
    )


def run():
    q = DATA[524]
    assert q.s == "NKR"
    rows = [boundary(t, q.x[0], q.x[2]) for t in q.t + np.array([-20, -10, 0, 10, 20])]
    assert all(
        r["W_needed_at_v"] > r["W_convex"] and r["W_needed_at_v"] > r["W_mirror"]
        for r in rows
    )
    save("solid_limits", rows)
    # At the required minimum v, maximize the K tangent over convex regular solids.
    # With dx independently subtracted from xNa and xRb, the required v decreases.
    bounds = []
    for dt in [0, 10, 20]:
        for dx in [0, 0.01, 0.02, 0.05]:
            v = (q.x[2] - dx) / (1 - q.x[0] + dx)
            cap = 2 * v * v + np.log1p(-v)
            lowest = boundary(q.t + dt, q.x[0], q.x[2])["delta_K"] / (R * (q.t + dt))
            bounds.append(
                dict(
                    dt=dt,
                    dx=dx,
                    v=v,
                    max_allowed=cap,
                    min_required=lowest,
                    excluded=int(cap < lowest),
                )
            )
    save("convex_exclusion", bounds)


if __name__ == "__main__":
    run()

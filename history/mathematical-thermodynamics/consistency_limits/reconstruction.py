"""Inverse entropy diagnostic. Excluded from the set of candidate equations."""

import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import BPoly
from base27 import save, R
from invariant_test import SOLID, latent_h, curvature
from tangent_gaps import end, entropy_at
from transfer_laws import calculation, drive
import heavy_transfer as ht


def terminal(j, x, i, delta):
    x0, t0 = end(j, i)
    dist = SOLID[i] - x
    width = SOLID[i] - x0
    lo, hi = 650.0, 1200.0
    for _ in range(44):
        t = (lo + hi) * 0.5
        f = ht.prior(j, x, t)
        ok = ht.fusion(j, t)[i] + f[0] + dist * f[3] + R * t * np.log(1 - abs(dist)) > 0
        lo = np.where(ok, t, lo)
        hi = np.where(ok, hi, t)
    slope = t * dist * curvature(j, x, t) / latent_h(j, x, t, "old")[i]
    return t + delta * (dist / width) ** 2, slope - 2 * delta * dist / width**2


def required(j, key, i, delta, n):
    x0, t0 = end(j, i)
    # Evaluate from contact outward. Keep at least 0.001 away from pure.
    x = np.linspace(x0, 0.001 if i else 0.999, n)
    a = SOLID[i]
    t, s = terminal(j, x, i, delta)
    init = entropy_at(j, key, i, delta)
    fun = drive(j, x, key)
    d = fun(t)[i] / t
    z = -d / (a - x) ** 2
    primitive = cumulative_simpson(
        z if not i else -z, x=x if not i else -x, initial=0.0
    )
    q = (a - x) * (init[0] / (a - x0) + primitive)
    p = (-d - q) / (a - x)
    assert abs(p[0] - init[1]) < 1.0e-8
    dd = (
        latent_h(j, x, t, key)[i] * s / (t * t * (a - x))
        - calculation(j, x, key)(t)[4] / t
        - R / (x * (1 - x))
    )
    f = fun(t)
    g = f + t * (q + (SOLID[:, None] - x) * p)
    assert abs(g[i]).max() < 1.0e-7
    return np.stack([x, t, q, p, dd, g[1 - i], g[2]])


def build(j, key, delta, n=301, m=121):
    left = required(j, key, 1, -delta, n)
    r = required(j, key, 0, delta, n)
    lo, hi = left[0, 0], r[0, 0]
    poly = BPoly.from_derivatives([lo, hi], [left[2:5, 0], r[2:5, 0]])
    x = np.linspace(lo, hi, m)
    v = np.stack([x, *[poly(x, k) for k in (0, 1, 2)]])
    field = np.column_stack([left[[0, 2, 3, 4], :0:-1], v, r[[0, 2, 3, 4], 1:]])
    return left, r, field


def central(j, key, field):
    x, q, p, c = field
    fun = drive(j, x, key)
    w = q + (SOLID[:, None] - x) * p
    a, b = 645.0, 1195.0
    for _ in range(35):
        t = (a + b) * 0.5
        z = fun(t) + t * w
        ok = z[2] > 0
        a = np.where(ok, t, a)
        b = np.where(ok, b, t)
    return t, np.max(z[:2]), np.max(abs(z[2]))


def witness(j, key, delta, n=301, m=121):
    a, b, field = build(j, key, delta, n, m)
    x, q, p, c = field
    T = np.linspace(732.9, 1360.0, 41)[:, None]
    dx = calculation(j, x, key)(T)[4]
    h = 1 + x * (1 - x) * (dx / T + c) / R
    k, r = np.unravel_index(h.argmin(), h.shape)
    core = slice(n - 1, n - 1 + m)
    t, opposite, err = central(j, key, field[:, core])
    # Residual at intermediate branch and apparent curvature are separate checks.
    active = max(a[5:].max(), b[5:].max(), opposite)
    profile = np.column_stack(
        [x, q, p, c, h.min(axis=0), np.r_[a[1, :0:-1], t, b[1, 1:]]]
    )
    row = [
        j,
        key,
        delta,
        n,
        m,
        q.min(),
        q.max(),
        abs(p).max(),
        c.min(),
        c.max(),
        h[k, r],
        T[k, 0],
        x[r],
        h[:, core].min(),
        min(h[:, :n].min(), h[:, -n:].min()),
        active,
        err,
        t.min(),
        t.max(),
        sum(np.diff(profile[:, 5])[:-1] * np.diff(profile[:, 5])[1:] < 0),
    ]
    return row, profile


def main():
    checks = []
    snapshots = []
    for j in (3, 4):
        for key in ("old", "induction", "trace", "coherent"):
            for d in range(6) if key != "old" else [0]:
                rec, p = witness(j, key, d)
                checks.append(rec)
                if d in (0, 2):
                    snapshots.extend([[j, key, d, *a] for a in p])
            if key == "trace":
                for d in (0, 2):
                    checks.append(witness(j, key, d, 601, 241)[0])
    save(
        "inverse_limits",
        "j key offset n m q_min q_max max_slope qxx_min qxx_max min_rel T_min x_min mid_min end_min max_drive root_error T_AB_min T_AB_max turns",
        checks,
    )
    save("inverse_path", "j key offset xLi q qx qxx min_rel T", snapshots)


if __name__ == "__main__":
    main()

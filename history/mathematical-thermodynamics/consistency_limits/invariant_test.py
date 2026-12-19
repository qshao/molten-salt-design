"""Tests for simultaneous preservation of thermal and phase properties.

All quantities use the same per-mole-of-salt basis as the historical binaries.
No measured tangents are assumed here. These are necessary conditions on a
hypothetical exact preservation of the previous phase diagram.
"""

import numpy as np
from scipy.optimize import root, brentq
from base27 import save, R
from transfer_laws import drive, surface
import heavy_transfer as ht

SOLID = np.array([1.0, 0.0, 0.5])
KEYS = ("induction", "trace", "dipole", "finite_Tm", "coherent")


def junction(j, i):
    r = root(
        lambda q: drive(j, q[0], "old")(q[1])[[i, 2]],
        [0.53 if i == 0 else 0.41, 755.0],
        tol=1e-10,
    )
    assert np.max(abs(r.fun)) < 1e-5
    x, t = r.x
    assert drive(j, x, "old")(t)[1 - i] < 0
    return x, t


def deriv(f, x, h):
    return (f(x - 2 * h) - 8 * f(x - h) + 8 * f(x + h) - f(x + 2 * h)) / (12 * h)


def latent(j, x, t, key):
    d = drive(j, x, key)
    return d(t) - t * deriv(d, t, 0.2)


def latent_h(j, x, t, key):
    """Independent calculation using analytical standard-state enthalpies."""
    li = 14518 - 0.008709 * t * t + 21.494 * t - 530000 / t
    if j == 3:
        b = 2388 - 0.019268 * t * t + 39.367 * t + 502000 / t
        c = 13700.0
    else:
        b = 3451 - 0.008872 * t * t + 27.372 * t
        c = 17950.0
    c -= ht.prior(j, 0.5, 1000.0)[1]

    def f(z):
        return surface(j, z, key)(t)[1]

    offset = SOLID.reshape((-1,) + (1,) * np.ndim(x)) - x
    return np.stack([li, b, c + 0 * t]) + f(x) + offset * deriv(f, x, 0.0005)


def curvature(j, x, t):
    return ht.prior(j, x, t)[4] + R * t / (x * (1 - x))


def branch(j, x, i):
    d = drive(j, x, "old")
    return brentq(lambda temp: d(temp)[i], 640.0, 900.0)


def tangents(j):
    rows = []
    thermal = []
    for key in KEYS:
        shifts = []
        for i in (0, 1):
            x, t = junction(j, i)
            idx = [i, 2]
            a = latent(j, x, t, "old")[idx]
            b = latent(j, x, t, key)[idx]
            err = max(abs(latent_h(j, x, t, key)[idx] - b))
            assert err < 0.01
            rel = b / a
            s = t * (SOLID[idx] - x) * curvature(j, x, t) / a
            traced = np.array(
                [deriv(lambda z: branch(j, z, k), x, 0.0001) for k in idx]
            )
            check = max(abs(traced - s))
            assert check < 0.001
            shift = b[1] - rel[0] * a[1]
            factor = np.sqrt(max(rel) / min(rel)) if min(rel) > 0 else np.nan
            rows.append([j, key, i, x, t, *a, *b, *rel, *s, check, err, shift, factor])
            shifts.append((shift, t))
        (h1, t1), (h2, t2) = shifts
        thermal.append([j, key, t1 - t2, h1 - h2, (h1 - h2) / (t1 - t2)])
    return rows, thermal


def compound(j, n):
    x = np.linspace(junction(j, 1)[0], junction(j, 0)[0], n)
    fun = drive(j, x, "old")
    a, b = 680.0, 860.0
    for _ in range(45):
        mid = 0.5 * (a + b)
        ok = fun(mid)[2] > 0
        a = np.where(ok, mid, a)
        b = np.where(ok, b, mid)
    t = 0.5 * (a + b)
    assert np.max(fun(t)) < 1.0e-5
    u = latent_h(j, x, t, "old")[2]
    c = curvature(j, x, t)
    assert np.min(u) > 0 and np.min(c) > 0
    h = ht.prior(j, x, t)[1]
    for key in KEYS:
        e = surface(j, x, key)(t)[1] - h
        integrand = -e * c / (t * u)
        yield [
            j,
            key,
            n,
            t.min(),
            t.max(),
            u.min(),
            c.min(),
            e.min(),
            e.max(),
            integrand.min(),
            integrand.max(),
            np.trapezoid(integrand, x),
        ]


def main():
    s, t = zip(*(tangents(j) for j in (3, 4)))
    save(
        "junctions",
        "j key i xLi T L_term L_mid new_term new_mid ratio_term ratio_mid slope_term slope_mid slope_check H_check solid_H min_factor",
        sum(s, []),
    )
    save("solid_shifts", "j key dT dH mean_Cp_shift", sum(t, []))
    save(
        "integral",
        "j key n Tmin Tmax Lmin gxx_min Hmin Hmax kernel_min kernel_max imbalance",
        [r for j in (3, 4) for n in (101, 201, 401, 801) for r in compound(j, n)],
    )


if __name__ == "__main__":
    main()

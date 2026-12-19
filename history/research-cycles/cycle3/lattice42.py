"""Common alkali-chloride solid. Maximize over a regular solution section.

n = Na fraction, p = Li/(Li+K). The fraction of K is 1-p on this section.
At fixed n the more favorable well is on the side with larger endpoint drive.
"""

from functools import lru_cache
import numpy as np
from math import log
from scipy.special import expit, xlogy
from scipy.optimize import brentq, minimize_scalar
from context42 import R
from chloride_phase42 import MODELS, pure, solid_max
import network42  # noqa: F401


def NK(t, legacy=False):
    return 14333 + t * (32.796 - (5.593 if legacy else 5.598) * log(t))


def ge(y, t, W, legacy=False):
    """Excess Gibbs energy, ambient gradient and Hessian of crystal."""
    l, n, k = y
    d = np.zeros(3)
    H = np.zeros((3, 3))
    v = 0.0
    for i, j, a, b in [
        (0, 1, 7500.0, 4600.0),
        (1, 2, NK(t, legacy) + 1639, 1639.0),
        (0, 2, W, 0.0),
    ]:
        u, w = y[i], y[j]
        c = a + b * (u - w)
        v += u * w * c
        d[i] += w * (c + b * u)
        d[j] += u * (c - b * w)
        H[i, j] = H[j, i] = c + b * (u - w)
        H[i, i] += 2 * b * w
        H[j, j] -= 2 * b * u
    return v, d, H


def solid_mu(y, t, W):
    g, d, H = ge(y, t, W)
    return R * t * np.log(y) + d + (g - y @ d)


def entropy(u):
    return xlogy(u, u) + xlogy(1 - u, 1 - u)


def field(n, d, t):
    return d[0] - d[2] + n * (NK(t) + 3278 * n - 12100 + 9200 * n)


def evalp(n, d, t, W, side=0):
    b = field(n, d, t)
    a = (1 - n) * (W - 2961 * n)
    # y = fraction of less favorable endmember. Ignore the equal maximum
    # on the other side. For zero field and a>2RT the middle root is unstable.
    u = abs(b)
    rt = R * t
    if a > 2 * rt:
        h = 2 * rt / a
        hi = 0.5 * h / (1 + np.sqrt(1 - h))
    else:
        hi = 0.5

    def f(x):
        return rt * log(x / (1 - x)) + u + a * (1 - 2 * x)

    lo = 1e-30
    if f(hi) <= 0:
        y = hi
    elif f(lo) > 0:
        y = lo
    else:
        y = brentq(f, lo, hi, xtol=1e-28)
    if b > 0 if side == 0 else side == 1:
        return 1 - y
    return y


def section(n, d, t, W):
    p = evalp(n, d, t, W)
    y = np.array([(1 - n) * p, n, (1 - n) * (1 - p)])
    v = y @ d - R * t * (entropy(n) + (1 - n) * entropy(p)) - ge(y, t, W)[0]
    return v, y


def vector(n, d, t, W):
    rt = R * t
    a = (1 - n) * (W - 2961 * n)
    b = field(n, d, t)
    # Solve for the minority by bisection in log odds.
    u = abs(b)
    hi = np.zeros_like(n)
    lo = -(a + u) / rt
    for _ in range(33):
        q = (lo + hi) / 2
        e = rt * q + u + a * (1 - 2 * expit(q))
        hi = np.where(e > 0, q, hi)
        lo = np.where(e > 0, lo, q)
    p = expit(np.where(b > 0, -q, q))
    return (
        d[2] * (1 - n)
        + d[1] * n
        + (1 - n) * (b * p - a * p * (1 - p) - rt * entropy(p))
        - rt * entropy(n)
        - n * (1 - n) * (NK(t) + 3278 * n)
    )


@lru_cache(None)
def grid(N):
    return np.unique(
        np.r_[
            np.linspace(1e-8, 1 - 1e-8, N + 1),
            np.geomspace(1e-13, 0.02, 42),
            1 - np.geomspace(1e-13, 0.02, 42),
        ]
    )


def wells(d, t, W, N=180):
    x = grid(N)
    # Explicitly include the two sides of each endpoint-field crossing.
    # Two stable phases can have very close sodium fractions. Without the
    # crossing a coarse section can merge two distinct local optima.
    b = NK(t) - 12100
    disc = b * b - 4 * 12478 * (d[0] - d[2])
    if disc >= 0:
        roots = [(-b + sign * np.sqrt(disc)) / (2 * 12478) for sign in [-1, 1]]
        extra = [
            r + v for r in roots if 1e-9 < r < 1 - 1e-9 for v in [-1.0e-10, 1.0e-10]
        ]
        if extra:
            x = np.unique(np.r_[x, extra])
    v = vector(x, d, t, W)
    ids = np.where((v >= np.r_[-np.inf, v[:-1]]) & (v >= np.r_[v[1:], -np.inf]))[0]
    out = []
    for j in ids:
        l, r = x[max(j - 1, 0)], x[min(j + 1, len(x) - 1)]

        def der(n):
            _, y = section(n, d, t, W)
            u = d - solid_mu(y, t, W)
            return u[1] - (u[0] * y[0] + u[2] * y[2]) / (y[0] + y[2])

        if der(l) > 0 > der(r):
            n = brentq(der, l, r, xtol=2e-14)
        else:
            n = minimize_scalar(
                lambda w: -section(w, d, t, W)[0],
                bounds=(l, r),
                method="bounded",
                options={"xatol": 1e-12},
            ).x
        a, b = section(n, d, t, W)
        if not out or np.max(abs(out[-1][1] - b)) > 1e-7:
            out.append((a, b))
    return sorted(out, key=lambda q: q[0], reverse=True)


def solid42(s, d, t, W):
    if s == "LNK":
        return wells(d, t, W)[0]
    if s == "LK":
        a, b = W, 0
    elif s == "LN":
        a, b = 12100.0, -9200.0
    elif s == "NK":
        z, y = solid_max(d[1], d[0], t, NK(t), 3278.0)
        return z, np.array([y, 1 - y])
    else:
        raise ValueError(s)
    z, y = solid_max(d[0], d[1], t, a, b)
    return z, np.array([1 - y, y])


def last(name, s, x, W):
    law = MODELS[name]

    def obs(t):
        d = law(s, "Cl", x, t) + pure(s, t)
        return solid42(s, d, t, W)

    t = brentq(lambda t: obs(t)[0], 480.0, 1300.0, xtol=1.0e-8)
    v, y = obs(t)
    assert abs(v) < 1e-4
    return t, y


if __name__ == "__main__":
    from path42 import records

    for i, s, x, h, t, c in records():
        if s != "LNK":
            continue
        for W in (24700.0, 100000.0):
            u, y = last("full1", s, x, W)
            print(i, W, round(u, 3), np.round(y, 6))

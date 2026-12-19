"""Isotropic bounded fields acting on one polarizable site.

m independent random directions. Use radial recurrences with piecewise
Gauss-Legendre quadrature, avoiding cancellations near r=0 at large m.
"""

import numpy as np
from scipy.optimize import brentq
from scipy.special import logsumexp
from functools import lru_cache
from base import H0, GB, HOT, D1, D2, R, TB, TE, save
from binary import score, SCORES
from contact import calibrate, Kernel
from ternary import Mixture, FIELDS


@lru_cache(None)
def measure(m, order=36):
    # p_{j+1}(r)/r = int_|1-r|^min(j,1+r) (p_j(t)/t) dt /2 .
    # Interpolate the quotient on integer intervals in Legendre polynomials.
    if m < 2:
        raise ValueError(m)
    u, w = np.polynomial.legendre.leggauss(order)
    f = np.full((2, order), 0.5)
    poly = np.polynomial.legendre
    proj = poly.legvander(u, order - 1) * (w[:, None] * (np.arange(order) + 0.5))
    r = np.arange(m)[:, None] + 0.5 * (u + 1)
    for j in range(2, m):
        c = poly.legint((f @ proj).T) * 0.5
        a = poly.legval(-1, c)
        length = poly.legval(1, c) - a
        # Directly sum the 1 or 2 complete/partial intervals. For r<1 the
        # lower limit uses the mirror image 1-r.
        left = poly.legval(u, c) - a[:, None]
        right = length[:, None] - left
        h = np.zeros((j + 1, order))
        h[0] = right[0, ::-1] + left[1]
        h[1:] += right
        h[1:j] += length[1:, None]
        h[1 : j - 1] += left[2:]
        f = 0.5 * np.maximum(h, 0)
    p = r * f * w * 0.5
    y = r * r / m
    assert abs(p.sum() - 1) < 1e-11 and abs((p * y).sum() - 1) < 1e-11
    assert abs((p * (y - 1) ** 2).sum() - 2 * (m - 1) / (3 * m)) < 1e-11
    mask = p > 0
    return y[mask], np.log(p[mask])


class Walk:
    def __init__(self, m, b, static=0.0, order=36):
        self.m, self.b, self.static = m, b, static
        if m:
            y, self.logw = measure(m, order)
            self.energy = -1.5 * R * b * y

    def __call__(self, T):
        if not self.m:
            assert T > self.b
            a = 1.5 * R
            u = self.b / (T - self.b)
            return np.array(
                [self.static + a * T * np.log1p(-self.b / T), self.static - a * T * u, a * u * u]
            )
        v = self.logw - self.energy / (R * T)
        z = logsumexp(v)
        p = np.exp(v - z)
        h = p @ self.energy
        return np.array(
            [self.static - R * T * z, self.static + h, p @ (self.energy - h) ** 2 / (R * T * T)]
        )


def tune(m, b, dh=0.0, order=36):
    o = Walk(m, b, order=order)
    o.static = H0 + dh - o(1176.0)[1]
    return o


def sec(m, b, order=36):
    o = Walk(m, b, order=order)
    return (o(1360.0)[1] - o(1176.0)[1]) / 184.0


def inside(f, a):
    from contact import shape

    def fn(x, t):
        v, d, dd = shape(a, x)
        g, h, c = f(t / v)
        return np.array([v * g, v * h, c, h * d, h * dd - d * d * t * c / v**2])

    return fn


def run():
    a = calibrate()
    eta = 2 * np.arctanh(a) / np.log(4.1 / 3.0)
    rows = []
    for m in (2, 3, 4, 5, 6, 8, 10, 12, 16, 24, 32, 48, 64, 0):
        for match in ["hot", "G"]:
            if match == "hot":
                b = brentq(lambda z: sec(m, z) - HOT, 0, 700 if m == 0 else 1500)
            else:
                b = brentq(
                    lambda z: tune(m, z)(TB)[0] - GB, 0, 700 if m == 2 else 550 if m != 3 else 600
                )
            o = tune(m, b)
            alt = tune(m, b, order=50)
            mismatch = np.max([abs(o(t) - alt(t)) for t in [TE, TB, 950.0, 1176.0, 1360.0]])
            assert mismatch < 1.0e-5
            s = score(Kernel(o, a))
            v = score(inside(o, a))
            mix = Mixture(o, eta)
            rows.append(
                [
                    m,
                    match,
                    b,
                    o.static,
                    1.5 * R * b,
                    o(TB)[0] - GB,
                    sec(m, b),
                    mismatch,
                    o(TE)[2],
                    *v[5:7],
                    v[10],
                    *s,
                    *mix.stats(),
                ]
            )
    save(
        "walk",
        "m match b static avg gain_error hot mismatch CpTE inside_RMS inside_max inside_H1176 "
        + SCORES
        + " "
        + FIELDS,
        rows,
    )
    changes = []
    for i in range(21):
        for j in range(21):
            shift = (i - 10) * D1 / 10
            hot = HOT + ((j - 10) * D2 / 10 - shift) / 184
            b = brentq(lambda z: sec(0, z) - hot, 0.0, 700.0)
            o = tune(0, b, shift)
            s = score(Kernel(o, a))
            mix = Mixture(o, eta)
            changes.append([i, j, b, o.static, o(TB)[0] - GB, hot, o(TE)[2], *s, *mix.stats()])
    save("gaussian", "i j b static gain_error hot CpTE " + SCORES + " " + FIELDS, changes)


if __name__ == "__main__":
    run()

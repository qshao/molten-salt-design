"""Transfer and cavity calculations for a two-state distortion model.

All h,J are divided by R, in kelvin. J is the total coupling incident at a site.
z=0 denotes the infinite-range reference. z=1 dimers, z=2 a chain, z>=3 regular
locally tree-like graphs. The common factor 2 of the high-T ensemble is removed.
"""

from math import log, log1p, tanh, exp
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq, root
from base import Joint, p, R, TB, HOT, SREF, setup, band, vib


def lc(x):
    return abs(x) + log1p(exp(-2 * abs(x))) - log(2.0)


def atanhprod(a, b):
    return 0.5 * (lc(a + b) - lc(a - b))


def spin(z, h, J, T):
    """Return g, H, Cp, mean, edge product, connected edge factor, stability gap."""
    if not (h > 0 and J >= 0 and T > 0 and z >= 0):
        raise ValueError((z, h, J, T))
    H = h / T
    if z == 0:
        B = J / T
        m = brentq(lambda m: m - tanh(H + B * m), 0.0, 1.0, xtol=1.0e-15)
        den = 1 - B * (1 - m * m)
        phi = lc(H + B * m) - 0.5 * B * m * m
        cv = (1 - m * m) * (H + B * m) ** 2 / den
        c = m * m
        a = 0.0
    else:
        k = J / (z * T)

        def f(u):
            return u - atanhprod(k, H + (z - 1) * u)

        u = brentq(f, 0.0, k + 1.0e-12, xtol=1.0e-15) if J > 0 else 0.0
        v = H + (z - 1) * u
        m = tanh(v + u)
        t = tanh(k)
        w = tanh(v)
        c = (t + w * w) / (1 + t * w * w)
        phi = lc(v + u) + z * (0.5 * lc(k) - lc(u) - 0.5 * log1p(t * w * w))
        p1, p2 = tanh(v + k), tanh(v - k)
        a, b = 0.5 * (p1 - p2), 0.5 * (p1 + p2)
        den = 1.0 - (z - 1) * a
        # dot denotes beta*d/dbeta with beta = 1/T
        du = (a * H + b * k) / den
        dv = H + (z - 1) * du
        dm = (1 - m * m) * (dv + du)
        dc = (
            (1.0 - t * t) * ((1.0 - w**4) * k + 2 * w * (1.0 - w * w) * dv) / (1.0 + t * w * w) ** 2
        )
        cv = H * dm + 0.5 * z * k * dc
    return -R * T * phi, -R * (h * m + J * c / 2), R * cv, m, c, a, den


@lru_cache(None)
def osc(t, case, n):
    return vib(t, case, n)


class Network(Joint):
    def __init__(self, z, h, J, case="V51", n=2, m=1.0, dh=0.0):
        self.z, self.field, self.J, self.case, self.n, self.m, self.dh = z, h, J, case, n, m, dh
        self.na = 8.34
        self.offset = self.state(1176.0)[1] - dh
        self.origin = (self.state(TB)[0] - self.offset) / TB
        setup(self)

    def state(self, t):
        return np.array(spin(self.z, self.field, self.J, t)[:3]) * self.m + osc(
            t, self.case, self.n
        )

    def h(self, t):
        return np.array([self.na * (t - 1360), 4 * (self.state(t)[1] - self.offset)])

    def q(self, t):
        tn = p.TB[0]
        return np.array(
            [
                self.na / R * (-1360 * (1 / t - 1 / tn) - np.log(t / tn)),
                4 / R * ((self.state(t)[0] - self.offset) / t - self.origin),
            ]
        )

    def cp(self, t):
        return np.array([self.na, 4 * self.state(t)[2]])

    def residual(self, hot):
        return np.array([self.origin + SREF, band(self, 1176, 1360) - hot])


def solve(z, case="V51", n=2, m=1.0, hot=HOT, dh=0.0, starts=None):
    ga = osc(TB, case, n)[0]
    ha = osc(1176.0, case, n)[1]
    hb = osc(1360.0, case, n)[1]
    needS = (-SREF - (ga - ha + dh) / TB) / m
    needC = (hot - (hb - ha) / 184) / m

    def resid(x):
        h, J = 1000 * x
        h = max(h, 0.00001)
        J = max(J, 0.0)
        g = spin(z, h, J, TB)[0]
        v = spin(z, h, J, 1176.0)[1]
        u = spin(z, h, J, 1360.0)[1]
        return np.array([(g - v) / TB - needS, (u - v) / 184 - needC])

    if starts is None:
        starts = [
            (0.001, 0.8),
            (0.003, 1.2),
            (0.01, 1.8),
            (0.2, 0.5),
            (0.5, 1.0),
            (1.2, 0.1),
            (0.1, 2.0),
            (1.8, 1.3),
            (0.02, 3.0),
            (0.001, 4.0),
            (0.2, 5.0),
            (3.0, 0.1),
            (2.0, 2.0),
        ]
    ans = []
    for v in starts:
        r = root(resid, v)
        if max(abs(r.fun)) < 1e-7 and min(r.x) > 1.0e-7 and max(r.x) < 10:
            if all(np.linalg.norm(r.x - w) > 1e-6 for w in ans):
                ans.append(r.x)
    return [Network(z, *y * 1000, case, n, m, dh) for y in sorted(ans, key=lambda y: y[0])]


if __name__ == "__main__":
    for case in ["none", "V51"]:
        for m in [1.0, 2.0]:
            for z in [1, 2, 3, 4, 6, 8, 12, 24, 60, 0]:
                r = solve(z, case, m=m)
                print(
                    case,
                    m,
                    z,
                    [
                        (
                            round(o.field, 4),
                            round(o.J, 3),
                            round(band(o, 884, 1083), 3),
                            round(o.fusion(), 1),
                        )
                        for o in r
                    ],
                )

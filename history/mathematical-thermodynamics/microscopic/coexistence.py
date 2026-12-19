"""Invert observed coexistence for composition response. No old binary g curves."""

from functools import lru_cache
from itertools import product
import numpy as np
from scipy.optimize import brentq
from base import R, HOT, L1, L2, p, save
from contact import calibrate, weight, Kernel, na_amplitude, CONSTANTS
from binary import score, SCORES
from network import spin, osc
from ternary import Z, Mixture, FIELDS
from transfer import nak
from coupled import Fluid
from scipy.optimize import root


def partial(x, t, i=0, j=2):
    mu = -R * t * np.log([x, 1.0 - x]) - p.f.fusion(t)[[i, j]]
    if (i, j) != (0, 2):
        solid = 18895.0 if i == 0 else 24770.0
        mu[1] += R * t * np.log1p(-np.exp(-solid / (R * t)))
    return mu


def inverse(x, t, i=0, j=2):
    u, v = partial(x, t, i, j)
    g = x * u + (1 - x) * v
    a = (u * x * x - v * (1 - x) ** 2) / (u * x * x + v * (1 - x) ** 2)
    g0 = g * (1 - a * (2 * x - 1)) / (4 * x * (1 - x))
    return a, g0, g, u, v


def fromT(a, t, i=0, j=2):
    # Eutectic condition for the known shape a. Use the physical local branch.
    def eq(x):
        u, v = partial(x, t, i, j)
        return u * x * x * (1 - a) - v * (1 - x) ** 2 * (1 + a)

    left, right = {(0, 2): (0.4, 0.6), (0, 1): (0.54, 0.68), (1, 2): (0.33, 0.47)}[(i, j)]
    x = brentq(eq, left, right)
    c, g0, *_ = inverse(x, t, i, j)
    assert abs(a - c) < 1.0e-8
    return x, g0


def fit_amplitude(name, tb, gb, h0, hot):
    if name == "inverse":
        a = hot * 1176 * 1360
        b = h0 + a / 1176
        s = (b - gb - a / (2 * tb)) / tb
        return lambda t: np.array([b - a / (2 * t) - s * t, b - a / t, a / t**2]), np.array(
            [a, b, s]
        )
    if name == "star8":
        m = Fluid(n=1)

        def error(y):
            p = y * 1000
            g = m.evaluate(0.5, tb, p, full=False)[0]
            l = m.evaluate(0.5, 1176.0, p, full=False)[1]
            h = m.evaluate(0.5, 1360.0, p, full=False)[1]
            return [(g - gb) / 1000, (l - h0) / 1000, (h - l) / 184 - hot]

        r = root(error, [3.11, 0.188, 1.137])
        assert max(abs(r.fun)) < 1e-7 and min(r.x) > 0
        par = r.x * 1.0e3

        @lru_cache(maxsize=2048)
        def f(t):
            return m.evaluate(0.5, t, par)[:3]

        return f, par
    z, case, n = CONSTANTS[name]

    def raw(t, field, J):
        return np.array(spin(z, field, J, t)[:3]) + osc(t, case, n)

    def error(arg):
        h, J = np.maximum(arg * 1000, 1.0e-9)
        b = raw(tb, h, J)
        l = raw(1176.0, h, J)
        a = raw(1360.0, h, J)
        return [(b[0] - l[1] - (gb - h0)) / tb, (a[1] - l[1]) / 184 - hot]

    r = root(error, [0.12, 1.09] if z == 8 else [0.058, 1.098])
    if max(abs(r.fun)) > 1e-7 or min(r.x) <= 0:
        raise ArithmeticError((name, tb, gb, h0, hot, r.x, r.fun))
    h, J = r.x * 1000
    static = h0 - raw(1176.0, h, J)[1]

    def fn(t):
        return raw(t, h, J) + np.array([static, static, 0.0])

    return fn, np.array([static, h, J])


class Direct(Mixture):
    def __init__(self, fn, eta, na_temp=922.15, nk_temp=994.15):
        z = Z**eta
        a1, a2 = weight(z[0], z[1]), weight(z[1], z[2])
        self.xna, g1 = fromT(a1, na_temp, 0, 1)
        self.xnk, g2 = fromT(a2, nk_temp, 1, 2)
        self.delta = np.array(
            [(g1 - na_amplitude(na_temp)[0]) / na_temp, 0.0, (g2 - nak(nk_temp)[0]) / nk_temp]
        )
        super().__init__(fn, eta)

    def amplitudes(self, t):
        val = super().amplitudes(t)
        val[:, 0] += t * self.delta
        return val


def run():
    a = calibrate(mode="free")
    eta = 2 * np.arctanh(a) / np.log(4.1 / 3.0)
    z = Z**eta
    inv, raw = [], []
    for i, j, temps, xs in [
        (0, 2, [760.15, 763.15, 765.15, 766.15], [0.50, 0.51, 0.52]),
        (0, 1, [922.15, 925.15], [0.60, 0.61, 0.62]),
        (1, 2, [972.15, 992.15, 994.15], [0.39, 0.4, 0.41]),
    ]:
        for t, x in product(temps, xs):
            c, g, v, u, w = inverse(x, t, i, j)
            inv.append([i, j, t, x, c, g, v, u, w])
        for t in temps:
            d = weight(z[i], z[j])
            try:
                x, g = fromT(d, t, i, j)
            except ValueError:
                x = g = np.nan
            raw.append([i, j, t, d, x, g])
    save("coexistence", "i j T x a equimolar_G G mu1 mu2", inv)
    save("temperature_only", "i j T a x equimolar_G", raw)
    data = []
    for tb in [760.15, 761.15, 762.15, 763.15, 764.15, 765.15, 766.15]:
        x, g = fromT(a, tb)
        for name in ["inverse", "tree8", "mean", "star8"]:
            f, par = fit_amplitude(name, tb, g, L1, HOT)
            assert abs(f(1176.0)[1] - L1) < 1.0e-4 and abs(f(1360.0)[1] - L2) < 1.0e-4
            assert abs(f(tb)[0] - g) < 1.0e-5
            m = Direct(f, eta)
            v = score(Kernel(f, a))
            assert abs(v[3] - x) < 1.0e-7 and abs(v[4] - tb) < 1.0e-5
            data.append([name, tb, a, g, *par, *v, *m.stats()])
    save(
        "independent_anchor", "name anchor_T a equimolar_G u0 u1 u2 " + SCORES + " " + FIELDS, data
    )


if __name__ == "__main__":
    run()

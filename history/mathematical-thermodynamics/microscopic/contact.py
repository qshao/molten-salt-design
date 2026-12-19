"""Static composition kernel from a common relaxation coordinate, with thermal amplitude."""

import numpy as np
from scipy.optimize import minimize_scalar, brentq, root
from base import p, R, GB, HOT, H0, TB, mixing, phase, save
from binary import score, SCORES, raw_table
from network import solve as solve
from functools import lru_cache

NAMES = ("inverse", "tree3", "tree8", "graph8", "star8", "mean")
CONSTANTS = {
    "tree3": (3, "none", 0),
    "tree8": (8, "V51", 1),
    "graph8": (8, "V51", 2),
    "mean": (0, "V51", 2),
}


def shape(a, x):
    m = 2 * x - 1
    den = 1 - a * m
    return np.array(
        [(1 - m * m) / den, 2 * (a - 2 * m + a * m * m) / den**2, -8 * (1 - a * a) / den**3]
    )


def weight(z1, z2, exponent=1.0):
    return np.tanh(0.5 * exponent * np.log(z2 / z1))


def calibrate(dh=0.0, hot=HOT, temps=(1176, 1360), drop=None, mode="fixed", weighted=False):
    def loss(a):
        val = 0.0
        for t in temps:
            k, h, u = mixing(t)
            if drop is not None and drop[0] == t:
                k, h, u = [np.delete(r, drop[1]) for r in [k, h, u]]
            v = shape(a, 1 - k)[0]
            level = H0 + dh + hot * (t - 1176)
            h = h + shape(0.0, 1 - k)[0] * (dh + (hot - HOT) * (t - 1176))
            if weighted:
                sel = np.isfinite(u)
                v, h = v[sel] / u[sel], h[sel] / u[sel]
            if mode == "free":
                level = v @ h / (v @ v)
            val += sum((v * level - h) ** 2)
        return val

    r = minimize_scalar(loss, bounds=(-0.75, 0.75), method="bounded", options={"xatol": 1e-13})
    assert r.success and abs(r.x) < 0.74999
    return r.x


class Kernel:
    def __init__(self, func, a):
        self.func, self.a = func, a

    def __call__(self, x, t):
        g, h, c = self.func(t)
        v, d, dd = shape(self.a, x)
        return np.array([g * v, h * v, c * v, g * d, g * dd])


def center(o):
    def f(t):
        g, h, c = o.state(t)
        return np.array([g + H0 - o.offset, h + H0 - o.offset, c])

    return f


def power(hot=HOT, dh=0.0):
    A = hot * 1176 * 1360
    B = H0 + dh + A / 1176
    S = (B - A / (2 * TB) - GB) / TB
    return lambda t: np.array([B - A / (2 * t) - t * S, B - A / t, A / t**2])


def amplitude(name):
    if name == "inverse":
        return power()
    if name == "star8":
        from coupled import Fluid, fit

        f = Fluid(n=1)
        (par,) = fit(f)

        @lru_cache(maxsize=4096)
        def val(t):
            return f.evaluate(0.5, t, par)[:3]

        return val
    (o,) = solve(*CONSTANTS[name])
    return center(o)


def na_amplitude(t, method="flat"):
    tb = p.TB[0]
    h = -7381 / 4
    gb = h + 2.169 * tb / 4
    c = 8.34 / 4
    if method == "flat":
        b = h - c * 1360
        g = b + (gb - b) * t / tb - t * c * np.log(t / tb)
        return np.array([g, h + c * (t - 1360), c])
    if method == "zero":
        return np.array([h + 2.169 * t / 4, h, 0.0])
    if method == "inverse":
        a = c * 1230 * 1470
        b = h + a / 1360
        return np.array([b - a / (2 * t) + (gb - b + a / (2 * tb)) * t / tb, b - a / t, a / t**2])
    raise ValueError(method)


def na_reference(x, t, method="flat"):
    y = 1 - x
    v = x * y
    b = -7565 + 368 * y
    s = -1.607 - 1.124 * y
    g, h, c = na_amplitude(t, method) - na_amplitude(t, "zero")
    y0 = b - s * t + 4 * g
    dg = -368 - 1.124 * t
    return np.array(
        [
            v * y0,
            v * (b + 4 * h),
            4 * c * v,
            (1 - 2 * x) * y0 + v * dg,
            -2 * y0 + 2 * (1 - 2 * x) * dg,
        ]
    )


def na_score(fn, detail=None, name=None):
    xp, obs = phase(1)

    def drive(x, t):
        g, h, c, gx, gxx = fn(x, t)
        v = np.log([x, 1 - x]) + (p.f.fusion(t)[:2] + g + np.array([1 - x, -x]) * gx) / (R * t)
        return np.array([v[0], np.logaddexp(v[1], v[0] - 18895 / (R * t))])

    r = root(lambda v: drive(*v), [0.5, 922.0])
    assert r.success and max(abs(r.fun)) < 1e-7
    vals = np.array([brentq(lambda t: max(drive(x, t)), 790.0, 1350.0) for x in xp])
    if detail is not None:
        detail.extend([name, x, a, b, b - a] for x, a, b in zip(xp, obs, vals))
    return [*r.x, *p.metrics(vals - obs)]


def run():
    a = calibrate()
    rows = []
    for mode in ["fixed", "free"]:
        for weighted in [0, 1]:
            for temp in [(1176,), (1360,), (1176, 1360)]:
                z = calibrate(temps=temp, mode=mode, weighted=weighted)
                exc = [
                    calibrate(temps=temp, drop=(t, i), mode=mode, weighted=weighted)
                    for t in temp
                    for i in range(len(mixing(t)[0]))
                ]
                rows.append([mode, weighted, "+".join(map(str, temp)), z, min(exc), max(exc)])
    save("asymmetry", "level weighted T a loo_min loo_max", rows)
    rows = []
    details = []
    for name in NAMES:
        f = amplitude(name)
        for label, q in [
            ("equal", 0.0),
            ("contact", weight(3, 4.1)),
            ("rms", weight(3, 4.1, 0.5)),
            ("third", weight(3, 4.1, 1 / 3)),
            ("fit", a),
            ("1176", calibrate(temps=(1176,))),
            ("1360", calibrate(temps=(1360,))),
        ]:
            m = Kernel(f, q)
            v = score(m)
            rows.append([name, label, q, *v])
            details.extend(raw_table(name + "_" + label, m))
    save("contact", "mode law a " + SCORES, rows)
    save(
        "contact_residuals",
        "name property xLi T observed uncertainty prediction difference",
        details,
    )
    rows, detail = [], []
    eta = 2 * np.arctanh(a) / np.log(4.1 / 3.0)
    for mode in ("zero", "flat", "inverse"):
        for name, q in [
            ("reference", np.nan),
            ("equal", 0.0),
            ("contact", weight(3, 3.8)),
            ("rms", weight(3, 3.8, 0.5)),
            ("third", weight(3, 3.8, 1 / 3)),
            ("transfer", weight(3, 3.8, eta)),
        ]:
            fn = (
                (lambda x, t: na_reference(x, t, mode))
                if name == "reference"
                else Kernel(lambda t: na_amplitude(t, mode), q)
            )
            rows.append([mode, name, q, *na_score(fn, detail, mode + "_" + name)])
    save("sodium", "mode name a xLi T phase_rms phase_max", rows)
    save("sodium_residuals", "name xLi observed predicted difference", detail)


if __name__ == "__main__":
    run()

"""Composition compatibility and digitization sensitivity on LiF-KF."""

from itertools import product
import numpy as np
from base import p, R, save, mixing, HOT, L1, L2
from contact import shape, Kernel, calibrate
from coexistence import partial, fromT, fit_amplitude
from binary import score, SCORES, liquidus, ref_model


def tilt():
    # Antisymmetric first-order contact term in H, estimated at fixed equimolar levels.
    params = []
    for t, m in [(1176, L1), (1360, L2)]:
        k, h, u = mixing(t)
        v = 4 * k * (1 - k)
        w = v * (1 - 2 * k)
        params.append(w @ (h - v * m) / (w @ w))
    b = np.diff(params)[0] / (L2 - L1)
    return params[0] - b * L1, b


def tilted(name, x, t):
    y = 1 - x
    u, v = partial(x, t)
    g = (u * x + v * y) / (4 * x * y)
    g1 = (u - v - 4 * (1 - 2 * x) * g) / (8 * x * y)
    g0 = g - (2 * x - 1) * g1
    f, _ = fit_amplitude(name, t, g0, L1, HOT)
    a, b = tilt()
    s = (a + b * g0 - g1) / t

    def val(x, t):
        g, h, c = f(t)
        q = a + b * g - t * s
        m = 2 * x - 1
        v = 4 * x * (1 - x)
        return np.array(
            [
                v * (g + q * m),
                v * (h + (a + b * h) * m),
                v * c * (1 + b * m),
                -4 * m * (g + q * m) + 2 * v * q,
                -8 * (g + q * m) - 16 * m * q,
            ]
        )

    return val, a, b, s


def solubility():
    a = calibrate(mode="free")
    for t in [760.15, 765.15, 766.15]:
        for x in [0.50, 0.51, 0.515, 0.52]:
            v, d, _ = shape(a, x)
            w = v + np.array([1.0 - x, -x]) * d
            q = partial(x, t)
            g = min(q / w)
            sol = 1 - np.exp((g * w - q) / (R * t))
            yield [t, x, a, *q, g, *sol]


def pixel():
    # At most six pixels in either direction, independent on each symbol.
    # Use the exact affine coordinate mapping in observations.py.
    from observations import kf, yticks

    ticks, left, right = map(np.array, yticks[2])

    def point(a, b):
        x = (a - (68 + 2 * b / 870)) / (1178 + 2 * b / 870)
        y = np.interp(-b, -((1 - x) * left + x * right), ticks) + 273.15
        return x, y

    for rad in (0, 2, 4, 6):
        for j, (a, b) in enumerate(kf):
            x, t = point(a, b)
            corners = [point(a + u, b + v) for u, v in product([-rad, rad], repeat=2)]
            yield j, rad, x, t, corners


def run():
    save("solubility", "T x a muLi muK Gmid KF_in_Li Li_in_K", solubility())
    rows = []
    detail = []
    a = calibrate(mode="free")
    for n in ["inverse", "tree8", "mean"]:
        for t in [760.15, 763.15, 765.15, 766.15]:
            for x in [0.50, 0.51, 0.515, 0.52]:
                f, A, B, S = tilted(n, x, t)
                r = score(f)
                assert abs(r[3] - x) < 1.0e-6 and abs(r[4] - t) < 1.0e-4
                assert (
                    min(
                        f(v, d)[4] + R * d / (v * (1 - v))
                        for v in np.linspace(0.02, 0.98, 21)
                        for d in [732.9, 765.0, 950.0, 1121.0, 1360.0]
                    )
                    > 0.0
                )
                rows.append([n, t, x, A, B, S, *r])
        t = 765.15
        x, gb = fromT(a, t)
        amp, _ = fit_amplitude(n, t, gb, L1, HOT)
        funcs = {
            "contact": Kernel(amp, a),
            "tilt50": tilted(n, 0.50, t)[0],
            "tilt51": tilted(n, 0.51, t)[0],
            "tilt52": tilted(n, 0.52, t)[0],
            "prior": ref_model(
                {"inverse": "inverse", "tree8": (8, "V51", 1), "mean": (0, "V51", 2)}[n]
            ),
        }
        for j, rad, x, y, corners in pixel():
            for label, f in funcs.items():
                center = liquidus(f, x) - y
                ds = np.array([liquidus(f, u) - v for u, v in corners])
                near = 0.0 if min(ds) <= 0 <= max(ds) else min(abs(ds))
                detail.append(
                    [n, label, j, rad, x, y, center, min(ds), max(ds), near, max(abs(ds))]
                )
    save("tilted", "name T x A beta S " + SCORES, rows)
    save("reading", "name model j radius x T residual low high nearest farthest", detail)
    sums = []
    for n, model, rad in product(["inverse", "tree8", "mean"], funcs, [0, 2, 4, 6]):
        a = np.array([r[-2:] for r in detail if r[0] == n and r[1] == model and r[3] == rad])
        sums.append([n, model, rad, *p.metrics(a[:, 0]), *p.metrics(a[:, 1])])
    save("pixel_bounds", "name model radius rms_min max_min rms_max max_max", sums)


if __name__ == "__main__":
    run()

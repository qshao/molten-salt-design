"""Transfer a thermal kernel to RbF and CsF. Parent binary anchors are retained.

Use a composition-independent descriptor for amplitude. No heavy-salt caloric
or phase residual is used to determine a coefficient. The low-temperature G
and high-temperature H surfaces already include historical data.
"""

import csv
import numpy as np
from probe import LI_K, R
from environment import Jet, ANCHOR, distribution, generating, field_energy, order
from phase import PRIOR
from scores import metrics
from intervals import save

DATA = np.genfromtxt(
    PRIOR / "inputs/alkali.csv", delimiter=",", names=True, dtype=None, encoding="utf8"
)
OBS = np.genfromtxt(PRIOR / "inputs/intervals.csv", delimiter=",", skip_header=1)
SALT, RAD, Z, ALPHA, PURE = [DATA[k] for k in ("species", "r", "z", "alpha", "pure")]
PURE[3] = np.polyfit(
    [1075.6, 1106.8, 1136.2, 1167.4, 1199.0],
    np.array([17274, 17855, 18383, 18896, 19349]) * 4.184,
    1,
)[0]
BANDS = {
    1: (1230.0, 1470.0, 2.085, 0.3175),
    2: (884.0, 1083.0, 7.6575, 1.0775),
    3: (985.0, 1286.0, 12.05, 1.45),
    4: (935.0, 1182.0, 24.225, 1.475),
}
# Tb,Th are inherited G and H reference temperatures for the heavier pairs.
REF = {3: (743.15, 1171.15), 4: (767.15, 1024.15)}
# Preserve the previous study's transfer descriptors instead of recalculating
# using the coordination scale from Igarashi, unavailable for the heavier pairs.
W = np.sqrt(Z)


def rules():
    for key, q in [
        ("common", None),
        ("radius", RAD),
        ("field", RAD**-2),
        ("volume", RAD**3),
        ("alpha", ALPHA),
        ("dipole", np.sqrt(ALPHA)),
        ("screen", ALPHA / RAD**3),
        ("induction", ALPHA / RAD**4),
    ]:
        b = 1 if q is None else (q - q[0]) ** 2
        s = b * W / (W[0] + W)
        yield key, s / s[2]


def prior(j, x, t):
    b = 1 - x
    if j == 3:
        h = -17155.0 - 6275 * x
        f = h - t * (-22.166 + 49.002 * b - 33.980 * b * b)
        d = -6275.0 - t * (-49.002 + 67.96 * b)
        dd = 67.96 * t
    elif j == 4:
        f = h = -11050.0 - 7450 * x - 5525 * x * b
        d = -7450.0 - 5525 * (1 - 2 * x)
        dd = 11050.0
    else:
        raise ValueError(j)
    v = x * b
    return np.stack(
        [v * f, v * h, 0.0 * v, v * d + (1 - 2 * x) * f, v * dd + 2 * (1 - 2 * x) * d - 2 * f]
    )


def kernel(j, x, t, gate):
    """Thermal kernel F, H, Cp, F_x, F_xx for a mole of the binary."""
    x = np.asarray(x, dtype=float)
    a = Jet(x, [0.0, 1.0, 0.0, 0.0])
    w, y = W[0], W[j]
    d = w * a + y * (1 - a)
    rho = 2 * (w + y) * a * (1 - a) / d
    g, h, c = LI_K.values(float(t))
    f = Jet.thermal(g, g - h, g - h - t * c)
    if gate:
        n, q = distribution(t, ANCHOR)
        b = a * w / d
        b0 = Jet(w / (w + y))
        scale = (1 - generating(b, n, q) - generating(1 - b, n, q)) / (
            1 - generating(b0, n, q) - generating(1 - b0, n, q)
        )
        u, e, v = order(t)
        f = f + field_energy(t, scale * LI_K.h, LI_K.j) - Jet.thermal(u, u - e, u - e - t * v)
    f = rho * f
    return np.stack(
        [f.v, f.v - f.d[..., 0], (f.d[..., 0] - f.h[..., 0, 0]) / t, f.d[..., 1], f.h[..., 1, 1]]
    )


def function(j, x, gate):
    """Return full Gibbs and first two x derivatives, with H,Cp at the central x."""
    x = np.asarray(x, dtype=float)
    tb, th = REF[j]
    g0 = kernel(j, x, tb, gate)
    h0 = kernel(j, x, th, gate)[1]
    # H is needed with its composition derivatives for the linear integration
    # constant. Fourth order centered finite differences at the *anchor*.
    step = min(2.0e-4, float(np.min(np.minimum(x, 1 - x))) / 3)
    if step < 1.0e-6:
        raise ValueError("Use interior test fractions")
    a, b, c, d = [kernel(j, x + i * step, th, gate)[1] for i in (-2, -1, 1, 2)]
    first = (a - 8 * b + 8 * c - d) / (12 * step)
    second = (-a + 16 * b - 30 * h0 + 16 * c - d) / (12 * step**2)
    direct = np.stack([h0, h0, 0.0 * x, first, second])
    linear = g0 - direct
    linear[1:3] = 0

    def at(t):
        return prior(j, x, t), kernel(j, x, t, gate) - direct - (t / tb) * linear

    return at


def fusion(j, t):
    li = 14518 + 128.435 * t + 0.008709 * t * t - 21.494 * t * np.log(t) - 265000 / t
    other = (
        2388 + 251.453 * t + 0.019268 * t**2 - 39.367 * t * np.log(t) + 251000 / t
        if j == 3
        else 3451 + 176.219 * t + 0.008872 * t * t - 27.372 * t * np.log(t)
    )
    compound = 13700 - 18.316 * t if j == 3 else 17950 - 23.400 * t
    return li, other, compound


def drives(j, x, t, g, gx):
    a, b, c = fusion(j, t)
    u = R * t * np.log(x) + g + (1 - x) * gx
    v = R * t * np.log1p(-x) + g - x * gx
    return np.stack([u + a, v + b, c + (u + v) / 2 - prior(j, 0.5, t)[0] + R * t * np.log(2.0)])


def points(j):
    with (PRIOR / "results/heavy_markers.csv").open() as f:
        rows = [
            r
            for r in csv.DictReader(f)
            if r["partner"] == SALT[j] and r["name"] == r["rule"] == "old"
        ]
    return list(r["ref"] for r in rows), *np.array(
        [[float(r[k]) for k in ("xLi", "T", "endmember_T")] for r in rows]
    ).T


def heat():
    result = []
    summaries = []
    pooled = []
    for gate in (False, True):
        d = []
        for j, x, t, s, y, b in OBS:
            j = int(j)
            factor = (kernel(j, x, s, gate)[1] - kernel(j, x, t, gate)[1]) / (s - t)
            d.append([j, x, t, s, y, b, x * PURE[0] + (1 - x) * PURE[j], factor])
        for name, ratios in rules():
            raw = []
            for j, x, t, s, y, b, p, q in d:
                pred = p + ratios[j] * q
                result.append(
                    [
                        int(gate),
                        name,
                        SALT[j],
                        x,
                        t,
                        s,
                        y,
                        b,
                        p,
                        ratios[j],
                        pred,
                        pred - y,
                        (pred - y) / b,
                    ]
                )
                if j > 2:
                    raw.append([pred - y, b])
            tm = []
            for j, (t, s, h, u) in BANDS.items():
                direct = (LI_K.values(s)[1] - LI_K.values(t)[1]) / (s - t)
                tm.append((ratios[j] * direct - h) / u)
                if not gate:
                    pooled.append(
                        [name, SALT[j], t, s, h, u, direct, ratios[j], direct * ratios[j], tm[-1]]
                    )
            summaries.append([int(gate), name, *metrics(*np.array(raw).T), *tm])
    save(
        "transfer_cp",
        "field rule salt xLi lo hi observed scale ideal multiplier predicted residual scaled",
        result,
    )
    save(
        "transfer_pooled",
        "rule salt lo hi observed scale original multiplier predicted scaled",
        pooled,
    )
    save(
        "transfer_heat",
        "field rule n rms max bias n_scaled inside scaled_rms scaled_worst Na K Rb Cs",
        summaries,
    )


def run():
    heat()
    peaks = []
    records = []
    for j in (3, 4):
        labels, x, obs, old = points(j)
        ratios = [("old", 0.0)] + [(k, q[j]) for k, q in rules()]
        scales = np.array([r for k, r in ratios])[:, None]
        for gate in (False, True):
            f = function(j, x, gate)
            # Find every upper-envelope crossing, including compound preemption.
            # A short temperature mesh isolates the highest downward crossing.
            temps = np.arange(640.0, 1361.0, 5.0)
            history = []
            for t in temps:
                a, b = f(t)
                v = a[:, None, :] + b[:, None, :] * scales
                history.append(drives(j, x, t, v[0], v[3]))
            history = np.stack(history)
            residual = history.max(axis=1)
            if np.any(residual[0] <= 0) or np.any(residual[-1] >= 0):
                raise ArithmeticError("bracket")
            counts = ((residual[:-1] > 0) & (residual[1:] <= 0)).sum(axis=0)
            # Use the values, T gradients and curvatures from a common T grid
            # by cubic spline for the small final root bracket.
            from scipy.interpolate import CubicSpline

            fit = CubicSpline(temps, history, axis=0)
            index = (len(temps) - 2 - np.argmax((residual > 0)[::-1], axis=0)) + 1
            assert (index < len(temps) - 1).all()
            lo, hi = temps[index], temps[index + 1]

            def residuals(t):
                v = t - lo0
                a, b, c, d = coef
                return ((a * v + b) * v + c) * v + d

            lo0 = lo.copy()
            coef = np.stack(
                [
                    fit.c[
                        k, index, :, np.arange(len(scales))[:, None], np.arange(len(x))
                    ].transpose(2, 0, 1)
                    for k in range(4)
                ]
            )
            for _ in range(33):
                temp = (lo + hi) / 2
                low = residuals(temp).max(axis=0) > 0
                lo, hi = np.where(low, temp, lo), np.where(low, hi, temp)
            line = residuals(temp)
            assert np.max(abs(line.max(axis=0))) < 1e-6
            assert np.max(abs(temp[0] - old)) < 1.0e-4
            # Inspect homogeneous stability and H extrema separately.
            u = np.linspace(0.005, 0.995, 199)
            f = function(j, u, gate)
            from shapes import reversals

            dat = []
            for t in np.linspace(732.9, 1360.0, 101):
                a, b = f(t)
                v = a[:, None, :] + b[:, None, :] * scales
                h = np.pad(v[1], ((0, 0), (1, 1)))
                curvature = 1 + u * (1 - u) * v[4] / (R * t)
                cp = u * PURE[0] + (1 - u) * PURE[j] + v[2]
                dat.append(
                    np.stack(
                        [
                            curvature.min(axis=1),
                            cp.min(axis=1),
                            cp.max(axis=1),
                            reversals(h.T),
                            v[1].max(axis=1),
                            v[1].min(axis=1),
                        ]
                    )
                )
            arr = np.stack(dat)
            for i, (rule, ratio) in enumerate(ratios):
                e = temp[i] - obs
                y = np.abs(e)
                peaks.append(
                    [
                        SALT[j],
                        int(gate),
                        rule,
                        ratio,
                        len(y),
                        np.mean(e * e) ** 0.5,
                        y.max(),
                        np.sort(y)[-3:].mean(),
                        e.mean(),
                        (line[2, i] > -1.0e-5).sum(),
                        counts[i].max(),
                        arr[:, 0, i].min(),
                        arr[:, 1, i].min(),
                        arr[:, 2, i].max(),
                        arr[:, 3, i].max(),
                        arr[:, 4, i].max(),
                        arr[:, 5, i].min(),
                    ]
                )
                for k, z in enumerate(x):
                    records.append(
                        [
                            SALT[j],
                            int(gate),
                            rule,
                            labels[k],
                            z,
                            obs[k],
                            temp[i, k],
                            e[k],
                            *line[:, i, k],
                        ]
                    )
    save(
        "transfer_phase",
        "salt field rule multiplier n rms max top3 bias compound max_crossings min_curvature min_cp max_cp max_H_turns highest_H lowest_H",
        peaks,
    )
    save(
        "transfer_markers",
        "salt field rule ref xLi observed predicted residual Li_drive other_drive compound_drive",
        records,
    )


if __name__ == "__main__":
    run()

"""Find measurable contrasts that separate mechanisms without adjusting parameters."""

import numpy as np
from probe import scenarios, fraction, A, observations
from phase import edge
from evaluate import value
from environment import ANCHOR, STATIC_ANCHOR, ANCHOR_ADD, REPEAT_ANCHOR, CENTER_ANCHOR
from population import FIXED
from intervals import save
from itertools import combinations

LK = (0, 2)
CASES = (FIXED, ANCHOR, STATIC_ANCHOR, REPEAT_ANCHOR, CENTER_ANCHOR, ANCHOR_ADD)
TEMP = (1121.0, 1176.0, 1250.0, 1360.0)


def contrast(x, t, m, params):
    r = fraction(x)[0]
    lo = value(edge(x, LK), t, params, m)[0]
    mid = value(edge(0.5, LK), t, params, m)[0]
    return lo - r * mid


def targets():
    _, params = scenarios()
    x = np.arange(1, 100) / 100
    r = fraction(x)[0]
    tests = []
    candidates = []
    for t in TEMP:
        for m in CASES:
            d = contrast(x, t, m, params)
            minimum = d.min(axis=0)
            maximum = d.max(axis=0)
            sep = np.maximum.reduce([np.zeros_like(x), minimum, -maximum])
            tol = sep / (2 * (1 + r))
            for u, v, w, low, high, q in zip(x, r, d[220], minimum, maximum, tol):
                tests.append([m.name, t, u, v, w, low, high, q])
            j = tol.argmax()
            candidates.append([m.name, t, x[j], r[j], d[220, j], minimum[j], maximum[j], tol[j]])
    cols = "model T xLi ratio central low high separated_halfwidth"
    save("two_points", cols, tests)
    save("two_point_best", cols, candidates)


def tolerance():
    # Extremes on a discrete grid of composition and temperature errors.
    # Use independent perturbations of both proportions and temperatures.
    # Alternative a offsets concern the old model only. They expose an
    # assumption of the contrast, rather than recalibrating the field model.
    _, params = scenarios()
    x = 0.08
    t = 1176.0
    r = fraction(x)[0]
    out = []
    for dx in (0.0, 0.0005, 0.001, 0.002):
        for dt in (0.0, 1.0, 3.0):
            xs = np.r_[x + dx * np.linspace(-1, 1, 9), 0.5 + dx * np.linspace(-1, 1, 9)]
            v = np.concatenate(
                [
                    value(edge(xs, LK), u, params, ANCHOR)[0]
                    for u in np.unique(t + dt * np.linspace(-1, 1, 5))
                ],
                axis=0,
            )
            ref = np.concatenate(
                [
                    value(edge(0.5, LK), u, params, FIXED)[0]
                    for u in np.unique(t + dt * np.linspace(-1, 1, 5))
                ],
                axis=0,
            )
            grid = v.reshape(-1, 441, 18)

            def limits(arr):
                # keep the thermal scenario identical within a comparison
                a, b = arr[..., :9], arr[..., 9:]
                lo = (a.min(axis=(0, 2)) - r * b.max(axis=(0, 2))).min()
                hi = (a.max(axis=(0, 2)) - r * b.min(axis=(0, 2))).max()
                return lo, hi

            lower, upper = limits(grid)
            for da in (0.0, 0.005, 0.01, 0.02, 0.04):
                base = []
                for a in np.unique(A + da * np.linspace(-1, 1, 9)):
                    rho = 4 * xs * (1 - xs) / (1 - a * (2 * xs - 1))
                    base.append(limits((ref * rho).reshape(-1, 441, 18)))
                l0, h0 = min(p[0] for p in base), max(p[1] for p in base)
                out.append([dx, dt, da, l0, h0, lower, upper, (lower - h0) / (2 * (1 + r))])
    save("pair_budget", "dx dt da null_low null_high field_low field_high allowed_halfwidth", out)


def triples():
    # Any single fixed-asymmetry shape H=rho H0 has 4x(1-x)/H
    # affine in d. If derivatives of the weights matter this identity need
    # not hold. Use the harmonic mean at opposite compositions here.
    ids, params = scenarios()
    x = np.arange(1, 50) / 100
    y = 1 - x
    z = np.r_[x, 0.5, y]
    out = []
    for t in TEMP:
        for m in CASES:
            h = value(edge(z, LK), t, params, m)[0]
            transformed = 4 * z * (1 - z) / h
            q = 1 / ((transformed[:, :49] + transformed[:, 50:]) / 2) - h[:, 49, None]
            center = h[:, 49, None]

            for j, u in enumerate(x):
                r0 = h[:, j]
                r1 = h[:, j + 50]
                v = 4 * u * (1 - u)

                def check(k):
                    a = r0 + k
                    c = r1 + k
                    return 2 * a * c / (v * (a + c)) - center[:, 0] + k

                # when k is the negative of the common half-width, the
                # observation most favorable to the null has minimum q.
                lo = 0.0
                hi = min(100.0, min(-r0) * 0.99, min(-r1) * 0.99)
                for _ in range(36):
                    mid = (lo + hi) / 2
                    if check(-mid).min() > 1.0e-8:
                        lo = mid
                    else:
                        hi = mid
                out.append(
                    [m.name, t, u, y[j], q[220, j], q[:, j].min(), q[:, j].max(), lo, lo / 2]
                )
    save(
        "three_points",
        "model T x_low x_high central low high null_reject_width disjoint_width",
        out,
    )


def current():
    # Two point test generalized to any three x: interval of the middle
    # if the two outer 4x(1-x)/H values can be joined by a straight line.
    out = []
    for name, (x, t, h, b) in observations().items():
        if name == "liquidus":
            continue
        valid = np.flatnonzero(np.isfinite(b))
        for i, j, k in combinations(valid[np.argsort(x[valid])], 3):
            u = (x[k] - x[j]) / (x[k] - x[i])

            def extreme(v):
                q = 4 * x * (1 - x) / (h + v * b)
                return 4 * x[j] * (1 - x[j]) / (u * q[i] + (1 - u) * q[k])

            lower, upper = extreme(-1), extreme(1)
            assert lower <= upper
            gap = max(h[j] - b[j] - upper, lower - h[j] - b[j])
            out.append([t[j], x[i], x[j], x[k], lower, upper, h[j] - b[j], h[j] + b[j], gap])
    save(
        "existing_triples",
        "T first middle last middle_low middle_high obs_low obs_high separation",
        out,
    )


if __name__ == "__main__":
    targets()
    tolerance()
    triples()
    current()

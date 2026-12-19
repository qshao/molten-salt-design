"""Diagnostics of the measurement operations, without correcting any observation."""

from itertools import combinations
import numpy as np
from probe import observations
from phase import edge, markers
from population import FIXED
from environment import ANCHOR, ANCHOR_ADD, STATIC_ANCHOR, REPEAT_ANCHOR
from model import state
from intervals import save
from tail import arr, reference_rows
from evaluate import liquidus
from sharing import CENTRAL


def subtraction():
    x, _, y, b = observations()["H1121"]
    candidates = {"quoted_JANAF": (27100.0, 27200.0), "checks": (27850.0, 28320.0)}
    groups = reference_rows()
    rows = []
    contrasts = []
    intervals = []
    comparison = []
    for label, (li, k) in candidates.items():
        signal = y + x * li + (1 - x) * k
        for a, d, v, q in zip(x, y, b, signal):
            rows.append([label, a, d, v, q, v / q, (v - 0.5) / (q + 5), (v + 0.5) / (q - 5)])
        intervals.append(
            [
                label,
                min(b / signal),
                max(b / signal),
                max((b - 0.5) / (signal + 5)),
                min((b + 0.5) / (signal - 5)),
            ]
        )
        for name, s in groups.items():
            residual = arr(s["H1121"])
            lo = (residual - b) / signal
            hi = (residual + b) / signal
            # A shared fractional error in total heat plus affine fusion error.
            # Every pair gives a necessary interval for the fusion slope.
            gap = []
            for i, j in combinations(x.argsort(), 2):
                gap.append((residual[i] - residual[j] - b[i] - b[j]) / (x[j] - x[i]))
            comparison.append(
                [name, label, lo.max(), hi.min(), x[lo.argmax()], x[hi.argmin()], max(gap)]
            )
            if label != "quoted_JANAF":
                continue
            for i, j, k in combinations(x.argsort(), 3):
                c = (x[k] - x[j]) / (x[k] - x[i])

                def chord(q):
                    return q[j] - c * q[i] - (1 - c) * q[k]

                denom = b[j] + c * b[i] + (1 - c) * b[k]
                contrasts.append(
                    [
                        name,
                        x[i],
                        x[j],
                        x[k],
                        chord(y),
                        chord(y + residual),
                        chord(residual),
                        denom,
                        chord(residual) / denom,
                    ]
                )
    save("signal", "choice xLi measurement width signal ratio rounded_lo rounded_hi", rows)
    save("signal_ratios", "choice min_ratio max_ratio common_low common_high", intervals)
    save(
        "common_error",
        "model choice required_min required_max lower_control upper_control minimum_drop_per_x",
        comparison,
    )
    save("chords", "model x1 x2 x3 measured predicted error width signed_ratio", contrasts)


def drawing():
    # Match inherited pixel resolutions. The assumed ±2 pixel error is a
    # reading sensitivity, separate from unknown measurement uncertainty.
    rows = []
    phase = []
    for m in [FIXED, ANCHOR, ANCHOR_ADD, STATIC_ANCHOR, REPEAT_ANCHOR]:
        for name, (x, t, y, b) in observations().items():
            if name not in ("H1176", "H1360"):
                continue
            t = t[0]
            dx = 2 / 1680.5
            dh = 2 * 6000 / 1236
            for i, a in enumerate(x):
                u = state(edge(a + dx * np.array([-1.0, 0.0, 1.0]), (0, 2)), t, m)
                e = u.h - y[i]
                v = b[i]
                rows.append(
                    [
                        m.name,
                        t,
                        a,
                        v,
                        e[1],
                        e.min() - dh,
                        e.max() + dh,
                        min(abs(e).min(), max(0.0, max(e.min(), -e.max()) - dh)) / (v + dh),
                        (max(abs(e)) + dh) / (v - dh),
                    ]
                )
        for j, (x, y) in enumerate(markers()):
            # Rough half-widths round outwards beyond two horizontal and two
            # vertical pixels. No extrapolation outside a single branch.
            pair = ((0, 1), (0, 2), (1, 2))[j]
            delta = 0.002
            width = 1.25
            z = (
                liquidus(edge(x[:, None] + delta * np.array([-1, 0, 1]), pair), CENTRAL, m)
                - y[:, None]
            )
            lo = z.min(axis=1) - width
            hi = z.max(axis=1) + width
            for a, t, v, c, d in zip(x, y, z[:, 1], lo, hi):
                phase.append([m.name, j, a, t, v, c, d, max(0.0, c, -d), max(abs(c), abs(d))])
    save("reading_heat", "model T xLi width error low high best_scaled worst_scaled", rows)
    save("reading_phase", "model binary first T error low high best_abs worst_abs", phase)


def planning():
    # Two disjoint error intervals of common half-width u require
    # 2u < |p-q|. Examine how this changes when anchor grids overlap.
    from evaluate import value
    from probe import scenarios

    ids, params = scenarios()
    x = np.linspace(0.01, 0.99, 99)
    z = edge(x, (0, 2))
    designs = []
    comparison = []
    for t in (900.0, 1000.0, 1050.0, 1121.0, 1176.0, 1250.0, 1360.0):
        allowed = liquidus(z, CENTRAL, ANCHOR) < t
        pred = {
            m.name: value(z, t, params, m)[0]
            for m in (FIXED, ANCHOR, STATIC_ANCHOR, REPEAT_ANCHOR, ANCHOR_ADD)
        }
        for m in (FIXED, STATIC_ANCHOR, REPEAT_ANCHOR, ANCHOR_ADD):
            p = pred[ANCHOR.name]
            q = pred[m.name]
            central = abs(p[220] - q[220])
            low = abs(p - q).min(axis=0)
            gap = np.maximum.reduce(
                [p.min(axis=0) - q.max(axis=0), q.min(axis=0) - p.max(axis=0), 0.0 * x]
            )
            for key, v in [("central", central), ("matched", low), ("unpaired", gap)]:
                k = np.where(allowed, v, -1.0).argmax()
                designs.append([m.name, t, key, x[k], v[k], v[k] / 2])
            for j, u in enumerate(x):
                if allowed[j]:
                    comparison.append([m.name, t, u, central[j], low[j], gap[j]])
    save("design", "alternative T criterion xLi separation half_separation", designs)
    save("design_full", "alternative T xLi central matched_min disjoint_gap", comparison)


if __name__ == "__main__":
    subtraction()
    drawing()
    planning()

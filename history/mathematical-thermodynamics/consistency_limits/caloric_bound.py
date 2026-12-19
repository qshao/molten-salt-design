"""Necessary, not sufficient, caloric behavior at neighboring compositions.

The weaker monotonicity test uses no convexity away from the two local
intervals. A curvature allowance quantifies a departure from a convex H.
"""

import numpy as np
from base27 import data, save, TEMPS, LK, PARAMS, CENTER
from phase import edge
from evaluate import value
from population import FIXED
from environment import ANCHOR, ANCHOR_ADD, VARIANTS

COLD, MIDDLE, HOT = TEMPS


def necessary(
    cold=1.0, middle=1.0, hot=1.0, mode="full", loss=0.0, guard=(0.0, 0.0, 0.0)
):
    """H'' >= -loss in J/mol per squared mole fraction on each stated interval.

    guard widens all graphically read coordinates by (dx, dy, dwidth).
    The cold series is assumed tabulated. Use conservative interval arithmetic
    via the monotone forms of the three secants.
    """
    (x, h, w), (a, g, u), (b, q, v) = data(mode).values()
    dx, dy, dw = guard
    xx = x[-1]
    i = x[0]
    assert (
        xx < a[-1] - dx
        and a[-1] + dx < a[-2] - dx
        and a[3] + dx < i < a[2] - dx
        and xx < b[-1] - dx
    )
    # For convex H on [x,a2], extrapolate back through the two KF-rich
    # hot measurements. The allowance comes from H + loss*x^2/2.
    lo_h = g[-1] - dy - middle * (u[-1] + dw)
    hi_n = g[-2] + dy + middle * (u[-2] + dw)
    assert lo_h > hi_n
    slope = (lo_h - hi_n) / (a[-2] - a[-1] + 2 * dx)
    lo = (
        lo_h
        + (a[-1] - dx - xx) * slope
        - loss / 2 * (a[-1] + dx - xx) * (a[-2] + dx - xx)
    )
    # At 1360 K interpolate to x from the pure KF limit.
    assert q[-1] + dy + hot * (v[-1] + dw) < 0
    hi = xx / (b[-1] + dx) * (q[-1] + dy + hot * (v[-1] + dw)) + loss / 2 * xx * (
        b[-1] + dx - xx
    )
    # At 1176 K upper bound the measurement at the first 1121 K composition.
    top = g + dy + middle * (u + dw)
    assert top[2] > top[3]
    high_mid = top[3] + (i - a[3] + dx) / (a[2] - a[3]) * (top[2] - top[3])
    high_mid += loss / 2 * (i - a[3] + dx) * (a[2] + dx - i)
    lower_early = (lo - h[-1] - cold * w[-1]) / (MIDDLE - COLD)
    upper_late = (hi - lo) / (HOT - MIDDLE)
    upper_mid = (high_mid - h[0] + cold * w[0]) / (MIDDLE - COLD)
    # For monotone H decreasing in x near KF, no slope information needed.
    weak = (lo_h - h[-1] - cold * w[-1]) / (MIDDLE - COLD)
    return np.array(
        [
            lo,
            hi,
            high_mid,
            lower_early,
            upper_late,
            upper_mid,
            weak,
            lower_early - upper_mid,
            2 * (lower_early - upper_late) / (HOT - COLD),
            lower_early / xx,
            (lo_h - h[-1] - cold * w[-1]) / (a[-1] - xx + dx),
        ]
    )


def threshold(mode, idx, how):
    def f(s):
        return necessary(*how(s), mode=mode)[idx]

    first = f(0.0)
    assert first > 0
    return first / (first - f(1.0))


def run():
    bound = []
    for mode in ("full", "just_widths", "rounded"):
        for s in (0.0, 0.75, 1.0, 1.05, 1.1, 1.25, 1.4, 1.5, 1.6, 1.75, 2.0):
            for loss in (0, 10000, 50000, 100000):
                for guard in [(0.0, 0.0, 0.0), (0.00035, 3.0, 2.0)]:
                    v = necessary(s, s, s, mode, loss, guard)
                    bound.append([mode, s, loss, *guard, *v])
    save(
        "thermal_bounds",
        "mode multiplier curvature_loss dx dy db middle_low hot_high center_high min_early max_late max_mid min_monotone early_minus_center min_drop_rate partial_Cp_floor slope_if_zero_early_Cp",
        bound,
    )
    cutoffs = []
    for k in (3, 6, 7, 8):
        for name, how in [
            ("all", lambda s: (s, s, s)),
            ("cold", lambda s: (s, 1.0, 1.0)),
            ("hot", lambda s: (1.0, s, s)),
        ]:
            # Linear extrapolation gives the threshold with the stated active secants.
            z = threshold("full", k, how)
            if z < 3:
                cutoffs.append(
                    [
                        (
                            "min_early"
                            if k == 3
                            else "min_monotone"
                            if k == 6
                            else "early_minus_center"
                            if k == 7
                            else "min_drop_rate"
                        ),
                        name,
                        z,
                    ]
                )
    save("thermal_thresholds", "inequality scale multiplier", cutoffs)
    curves = []
    X = [0.0971, 0.5229]
    x = edge(np.array(X), LK)
    for m in (FIXED, *VARIANTS):
        h = np.stack([value(x, t, PARAMS, m)[0] for t in TEMPS])
        changes = np.diff(h, axis=0) / np.diff(TEMPS)[:, None, None]
        early, late = changes[:, :, 0]
        center = changes[0, :, 1]
        r = (early - late) * 2 / (HOT - COLD)
        for name, a in [
            ("early", early),
            ("late", late),
            ("early_minus_center", early - center),
            ("drop_rate", r),
        ]:
            curves.append([m.name, name, a.min(), a[CENTER], a.max()])
    save("caloric_secants", "model measure low central high", curves)
    offsets = []
    for m in (FIXED, ANCHOR, ANCHOR_ADD):
        y = []
        for t, (u, z, w) in data().items():
            model = value(edge(u, LK), t, PARAMS, m)[0]
            y.append((model[:, -1] - z[-1], w[-1]))
        for i, j in ((0, 1), (1, 2), (0, 2)):
            a, b = y[i], y[j]
            gap = abs(a[0] - b[0])
            budget = a[1] + b[1]
            offsets.append(
                [
                    m.name,
                    TEMPS[i],
                    TEMPS[j],
                    budget,
                    gap.min(),
                    gap[CENTER],
                    gap.max(),
                    (gap <= budget).sum(),
                    max(0.0, gap.min() - budget),
                ]
            )
    save(
        "offsets",
        "model T1 T2 combined_width smallest_difference difference largest_difference compatible minimum_differential_shift",
        offsets,
    )


if __name__ == "__main__":
    run()

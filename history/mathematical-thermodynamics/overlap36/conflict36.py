"""Independent phase/heat incompatibility for symmetric curvature with a single sign."""

from math import log, sqrt, exp
import numpy as np
from scipy.optimize import brentq
from ladder35 import R, read, save
from solids36 import costs, sp_terms


def delta(i, x, t, kind):
    # Required excess chemical potential divided by RT at pure-solid saturation.
    return -costs("LC", "F", t, kind)[0][i] / (R * t) - log(x)


def inverse_pair(i, x, t, d, kind):
    """Equimolar GE/(RT) implied by the activity at one rich composition."""
    v = delta(i, x, t, kind)
    if d == 0:
        return v / (4 * (1 - x) ** 2)
    diag = x * x * exp(2 * v / d)
    m = x - diag
    if m <= 0 or 1 - x <= m:
        return float("nan")
    k = m / sqrt(diag * (1 - x - m))
    return -d * 0.5 * log((1 + k) / 2)


def monotone_exchange(tlow, thigh, htop, cp, scale, prior):
    """H_liq(t) bounded by lower drop and first drop above the reference."""
    rows = [
        q
        for q in read("beilmann", "inputs")
        if q["j"] == "4" and float(q["xLi"]) == 0.5
    ]
    t0, h0, s0 = max(
        [
            (float(q["T"]), float(q["H"]), float(q["sd"]))
            for q in rows
            if float(q["T"]) <= tlow
        ]
    )
    t1, h1, s1 = min(
        [
            (float(q["T"]), float(q["H"]), float(q["sd"]))
            for q in rows
            if float(q["T"]) >= prior
        ]
    )
    allowed = h1 - h0 + scale * (s0 + s1)
    # Bound absolute Hmix with |Hmix(prior)| as an upper bound only. Ignore
    # beneficial sign cancellations. The pure baseline can vary independently.
    hbound = htop + max(allowed, cp * (prior - tlow))
    return t0, t1, allowed, hbound, hbound / R * (1 / tlow - 1 / thigh)


def row(kind, dx, shift, widen, scale, hmax, cpmax):
    # shift covers common calibration variation within allowed temperature range.
    lithium, c = [q for q in read("lipkina", "inputs") if q["point"] in ("4", "13")]
    t1, t2 = float(lithium["T"]) + shift, float(c["T"]) + shift
    tl = t1 - widen
    th = t2 + widen
    # Keep the liquid bracket for the enthalpy bound. T cannot precede the first drop.
    assert tl >= 935.2 and th < 1024.15
    lupper = delta(0, 0.65 - dx, t1 + widen, kind)
    clower = delta(1, 0.85 + dx, t2 - widen, kind)
    # These two intervals do not need to be ordered in temperature.
    gap = clower - lupper if lupper < 0 < clower else 0.0
    _, _, drop, hbound, budget = monotone_exchange(tl, th, hmax, cpmax, scale, 1024.15)
    necessary = gap * R / (1 / tl - 1 / th)
    return [
        kind,
        dx,
        shift,
        widen,
        scale,
        hmax,
        cpmax,
        tl,
        th,
        lupper,
        clower,
        gap,
        necessary,
        drop,
        hbound,
        budget,
        gap - budget,
        1 - exp(-max(0, clower)),
        1 - exp(-max(0, clower - budget)),
    ]


def main():
    h = abs(sp_terms("LC", "F", np.array([0.5, 0.5]), 1024.15)[2])
    base = []
    for kind in ("table", "delta", "janaf"):
        for dx in [0.0, 0.003, 0.01, 0.02, 0.03, 0.04, 0.05]:
            for halfwidth in [0.0, 2.5]:
                for scale, heat, cp in [
                    (1, h, 69.12),
                    (2, 6000.0, 90.0),
                    (3, 10000.0, 100.0),
                ]:
                    base.append(row(kind, dx, 0.0, halfwidth, scale, heat, cp))
    save(
        "conflict",
        "standard dx shift width drop_scales Hmax Cpmax Tlo Thi upper_L lower_C gap H_required drop_upper H_bound budget excess_fraction min_Cs_dilution relaxed_Cs_dilution",
        base,
    )
    rows = []
    for kind in ("table", "delta", "janaf"):
        for d in (1, 2, 3, 4, 6, 8, 12, 1000, 0):
            for i, x, t in [(0, 0.65, 938.2), (1, 0.85, 940.7)]:
                for dx in [0, 0.01]:
                    box = [
                        inverse_pair(i, x + u, t + v, d, kind)
                        for u in (-dx, dx)
                        for v in (-2.5, 2.5)
                    ]
                    rows.append(
                        [
                            kind,
                            d,
                            i,
                            x,
                            t,
                            dx,
                            inverse_pair(i, x, t, d, kind),
                            min(box),
                            max(box),
                        ]
                    )
    save(
        "pair_inverse",
        "standard degree solid x_solid T dx central minimum maximum",
        rows,
    )
    # Largest equal perturbation in nominal mole fraction that preserves the sign tests.
    out = []
    for kind in ("table", "delta", "janaf"):
        for i, x, t in [(0, 0.65, 940.7), (1, 0.85, 938.2)]:
            x0 = exp(-costs("LC", "F", t, kind)[0][i] / (R * t))
            t0 = brentq(lambda u: delta(i, x, u, kind), 850.0, 1024.0)
            out.append([kind, i, x, t, x0, x0 - x, t0, t0 - t])
    save("phase_switches", "standard solid x_solid T ideal_x dx ideal_T dT", out)
    # Confirm signs of temperature derivatives analytically with interval bounds.
    checks = []
    from solids36 import standard
    from ladder35 import pure

    for kind in ("table", "delta", "janaf"):
        for i in [0, 1]:
            if kind == "table":
                tm, a, b, c, e, f = standard("LC", "F")[:, i]
                low = a - c * 943.2**2 - e * 935.7 + min(2 * f / 943.2, 2 * f / 935.7)
            else:
                tm, h, dc = pure("LC", "F")
                low = h[i] + (dc[i] * (935.7 - tm[i]) if kind == "delta" else 0.0)
            checks.append([kind, i, low])
    save("fusion_sign", "standard solid Hfus_lower", checks)


if __name__ == "__main__":
    main()

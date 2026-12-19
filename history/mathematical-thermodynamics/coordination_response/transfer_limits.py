"""Necessary conditions for any nonnegative amplitude of one thermal kernel.

No amplitude is selected. Use one interval system for every composition,
both weighted and plain. Phase markers have no reported common uncertainty.
The tolerances below are diagnostic sweeps in kelvin.
"""

import numpy as np
from heavy_transfer import BANDS, REF, OBS, SALT, PURE, kernel, points, drives, function
from intervals import save, allowed
from probe import LI_K


def intersection(intervals, condition):
    return [pair for x in intervals for pair in allowed([np.r_[condition, 0.0]], x)]


def caloric(j, gate, pooled):
    t, s, v, b = BANDS[j]
    ratio = (LI_K.values(s)[1] - LI_K.values(t)[1]) / (s - t)
    if pooled:
        return [((v - b) / ratio, (v + b) / ratio)]
    ok = [(0.0, np.inf)]
    for k, x, t, s, y, b in OBS:
        if k != j:
            continue
        gain = (kernel(j, x, s, gate)[1] - kernel(j, x, t, gate)[1]) / (s - t)
        u = x * PURE[0] + (1 - x) * PURE[j] - y
        ok = intersection(ok, [u - b, gain])
        ok = intersection(ok, [-u - b, -gain])
    return ok


def phase_checks(j, gate, tolerance):
    _, x, t, _ = points(j)
    crossing = []
    for a, b in zip(x, t):
        fn = function(j, a, gate)
        limits = []
        for u in (b - tolerance, b + tolerance):
            p, q = fn(u)
            base = drives(j, a, u, p[0], p[3])
            effect = drives(j, a, u, p[0] + q[0], p[3] + q[3]) - base
            limits.append(np.column_stack([base, effect]))
        crossing.append(limits)
    return crossing


def sorted_union(seq):
    out = []
    for a, b in sorted(seq):
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(b, out[-1][1]))
        else:
            out.append((a, b))
    return out


def constrain(checks, ok):
    for lo, hi in checks:
        for cond in hi:
            ok = intersection(ok, cond)
        ok = sorted_union([z for cond in lo for z in intersection(ok, -cond)])
    return ok


def run():
    result = []
    bounds = []
    for j in (3, 4):
        x = np.array([0.5])
        u0 = REF[j][1]
        temps = np.linspace(u0, 1360.0, 601)
        for gate in (False, True):
            widths = (caloric(j, gate, False), caloric(j, gate, True))
            for name, limits in zip(("separate", "pooled"), widths):
                assert len(limits) == 1
                low, high = limits[0]
                ref, change = function(j, x, gate)(1360.0)
                ref, change = ref[1, 0], change[1, 0]
                y = LI_K.values(u0)[1]
                v = np.array([LI_K.values(u)[1] - y for u in temps])
                assert np.all(np.diff(v) > 0)
                ranges = np.interp(
                    -ref / np.array([high, low]), v, temps, left=np.nan, right=np.nan
                )
                bounds.append(
                    [
                        SALT[j],
                        int(gate),
                        name,
                        low,
                        high,
                        ref,
                        change,
                        ref + low * change,
                        ref + high * change,
                        *ranges,
                    ]
                )
            for tol in (5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 60.0):
                checks = phase_checks(j, gate, tol)
                for name, limits in zip(
                    ("separate", "pooled", "phase_only"), (*widths, [(0.0, np.inf)])
                ):
                    z = constrain(checks, limits)
                    count = sum(bool(constrain([k], limits)) for k in checks)
                    result.append(
                        [
                            SALT[j],
                            int(gate),
                            name,
                            tol,
                            len(checks),
                            count,
                            len(z),
                            "|".join(f"{a:.8g} to {b:.8g}" for a, b in z),
                        ]
                    )
    save(
        "transfer_bounds",
        "salt field test low high H_ref gain H1360_low H1360_high first_zero last_zero",
        bounds,
    )
    save(
        "transfer_feasibility",
        "salt field test tolerance n individually_possible joint_components intervals",
        result,
    )


if __name__ == "__main__":
    run()

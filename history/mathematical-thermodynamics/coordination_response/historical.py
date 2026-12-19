"""Matched binary tests against earlier thermal laws and the historical assessment."""

import numpy as np
from scipy.optimize import brentq

from probe import R, LI_K, observations, fraction
from phase import markers, edge, pure_fusion, BINARIES, EDGE
from predict import amplitude
from population import FIXED, PURE_CP
from intervals import save
from tail import reference_rows, full, arr, FIELDS
from scores import metrics
from model import state


def assessment(i, x, t):
    z = 1 - x
    if i == 0:
        u = -7565 + 368 * z
        s = -1.607 - 1.124 * z
        du, ds = -368.0, 1.124
    elif i == 1:
        u = -19251 - 1205 * z + 4732 * z * z
        s = -1.375 - 3.146 * x
        du, ds = 1205 - 9464 * z, -3.146
    elif i == 2:
        u, s, du, ds = -355.0, -2.541, 0.0, 0.0
    else:
        raise ValueError(i)
    f = u - t * s
    g = x * z * f
    gx = (1 - 2 * x) * f + x * z * (du - t * ds)
    return g, x * z * u, gx


def inverse(t):
    # Inherit prior equimolar G at the reference temperature and hot H difference.
    ref = 764.976822
    h0 = LI_K.values(1176.0)[1]
    hot_h = LI_K.values(1360.0)[1]
    g = h0 + ref * 2.948 / 4
    a = (hot_h - h0) * 1176 * 1360 / 184
    u = h0 + a / 1176
    s = (u - a / (2 * ref) - g) / ref
    return u - a / (2 * t) - t * s, u - a / t


def values(name, x, t):
    if name == "assessment":
        return assessment(1, x, t)
    g, h = inverse(t) if name == "inverse" else amplitude(t, "rotor")[:2]
    r, dx, _ = fraction(x)
    return g * r, h * r, g * dx


def phase(x, i, name="assessment"):
    a, b = BINARIES[i]

    def f(t):
        g, h, d = assessment(i, x, t) if name == "assessment" else values(name, x, t)
        u, v = np.asarray(pure_fusion(t))[[a, b]]
        left = np.log(x) + (u + g + (1 - x) * d) / (R * t)
        right = np.log(1 - x) + (v + g - x * d) / (R * t)
        if i != 1:
            cost = 18895.0 if i == 0 else 24770.0
            right = np.logaddexp(right, left - cost / (R * t))
        return max(left, right)

    return brentq(f, 700.0, 1360.0)


def reference(name):
    groups = {}
    for k, (x, t, y, b) in observations().items():
        if k == "liquidus":
            groups["LiK_liquidus"] = np.array([phase(q, 1, name) for q in x]) - y
        else:
            groups[k] = values(name, x, t[0])[1] - y
    cp = []
    for f, lo, hi, c, scale in [
        (0.75, 1158.0, 1344.0, 69.1, 4.6),
        (0.5, 884.0, 1083.0, 77.1, 5.8),
        (0.25, 1157.0, 1330.0, 75.0, 5.5),
    ]:
        x = edge(f, (0, 2))
        e = (values(name, f, hi)[1] - values(name, f, lo)[1]) / (hi - lo)
        cp.append(x @ PURE_CP + e - c)
    groups["Cp_beil"] = np.array(cp)
    return groups


def run():
    evidence = reference_rows()
    selected = [
        "anchored_field",
        "anchored_add",
        "fixed",
        "relax",
        "bond",
        "weighted",
        "field",
        "weighted_field",
        "add_temperature",
        "add_weighted",
        "rms_weighted",
    ]
    table = []
    report = []
    residuals = []
    for name in ("assessment", "inverse", "rotor", *selected):
        comp = (
            {
                k: arr(evidence[name][k])
                for k in ("H1121", "H1176", "H1360", "Cp_beil", "LiK_liquidus")
            }
            if name in selected
            else reference(name)
        )
        groups = {}
        for k, r in comp.items():
            b = arr(evidence["fixed"][k], "scale")
            table.append([name, k, *metrics(r, b)])
            if np.isfinite(b).any():
                ok = np.isfinite(b)
                groups[k] = (r[ok] / b[ok])[None, :]
        report.append(
            [name, *full(groups)[0], *metrics(comp["LiK_liquidus"], np.full(10, np.nan))[1:3]]
        )
    save(
        "historical", "model source n rms worst bias n_scaled inside scaled_rms scaled_worst", table
    )
    save("historical_balance", "model " + FIELDS + " phase_rms phase_worst", report)
    for i, (x, y) in enumerate(markers()):
        for a, t in zip(x, y):
            p = phase(a, i)
            central = arr(evidence["fixed"][EDGE[i] + "_liquidus"])[np.argmin(abs(x - a))]
            residuals.append([EDGE[i], a, t, p, p - t, central, central - p + t])
    save(
        "assessment_check",
        "pair fraction_first measured assessed old_error fixed_error change",
        residuals,
    )
    rows = []
    x, y = markers()[0]
    for a, t in zip(x, y):
        z = edge(a, BINARIES[0])
        li, na = np.log(z[:2]) + (np.array(pure_fusion(t))[:2] + state(z, t, FIXED).mu[:2]) / (
            R * t
        )
        if na >= 0:
            raise ArithmeticError("NaF reference already supersaturated")
        penalty = R * t * (li - np.log(-np.expm1(na)))

        def bound(t):
            z = edge(a, BINARIES[0])
            return np.log(z[1]) + (
                pure_fusion(t)[1] + state(z, t, FIXED, extrapolate=True).mu[1]
            ) / (R * t)

        rows.append([a, t, li, na, penalty, brentq(bound, 500.0, 1360.0) if a < 0.61 else np.nan])
    save(
        "solid_diagnostic", "xLi measured ln_aLi_s ln_aNa_s implied_penalty pure_NaF_crossing", rows
    )


if __name__ == "__main__":
    run()

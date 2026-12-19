"""Analytical tests against *all* fixed two-body preferences in the pair entropy."""

import math
import numpy as np
from scipy.special import lambertw
from ladder35 import R, read, save
from solids36 import sp_terms, phase, point, costs
from validation36 import cpbase
from curves36 import marker_data

W = float(lambertw(1 / math.e).real)


def enthalpy_lines():
    rows = []
    for q in read("observations", "inputs"):
        u, t, y, w = map(float, [q[k] for k in ("x", "T", "H", "width")])
        rows.append(("LK", u, t, y, w, "measured"))
    for q in read("markers", "inputs"):
        if q["series"] == "D2a":
            x = 1 - (float(q["px"]) - 188) / 581
            y = (65 - float(q["py"])) * 6500 / 539
            rows.append(("LC", x, 1024.0, y, None, "symbols"))
    return rows


def bounds(x, low, H, d=1.0):
    """Both bounds are for the positive response, normalized per salt mole."""
    p0 = 2 * x * (1 - x)
    pm = 2 * min(x, 1 - x)
    thermal = W * pm / p0 * abs(H) / low
    entropic = H**2 / (2 * d * R * low**2 * p0**2)
    return thermal, entropic


def capability():
    rows = []
    checks = []
    for q in read("printed_slopes", "inputs"):
        if q["j"] != "4":
            continue
        x, cp, unc = [float(q[k]) for k in ("xLi", "Cp", "scale")]
        low = min(
            float(r["T"])
            for r in read("beilmann", "inputs")
            if r["j"] == "4" and float(r["xLi"]) == x
        )
        v = np.array([x, 1 - x])
        base = cpbase("LC", "F") @ v
        href = sp_terms("LC", "F", v, 1024.15)[2]
        target = cp - unc - base
        for d in (1, 2, 4, 6, 8, 12):
            th, ent = bounds(x, low, href, d)
            rows.append(
                [
                    "LC",
                    x,
                    low,
                    href,
                    d,
                    base,
                    cp,
                    unc,
                    target,
                    th,
                    ent,
                    target - th,
                    target - ent,
                    target * abs(href) / th if target > 0 else None,
                    abs(href) * math.sqrt(target / ent) if target > 0 else None,
                ]
            )
    save(
        "thermal_exclusion",
        "system xLi T_low Href degree baseline reported scale min_CpE thermal_bound affine_bound missing_thermal missing_affine need_absH_thermal need_absH_affine",
        rows,
    )
    for s, x, t, h, w, src in enthalpy_lines():
        if s == "LC":
            ref = sp_terms("LC", "F", np.array([x, 1 - x]), t)[2]
            checks.append([s, x, t, h, ref, ref - h])
    save("Cs_heat_check", "system xLi T symbol polynomial difference", checks)
    rows = []
    # Use measured H at its actual fraction. A phase-panel thermal comparison
    # at a nearby composition requires a separate composition bound.
    for s, x, t, h, w, src in enthalpy_lines():
        low = 884.5 if s == "LK" else 935.2
        th, ent = bounds(x, low, abs(h) + (w or 0))
        rows.append([s, x, t, h, w, src, low, th, ent])
    save(
        "nearby_heat_limits",
        "system xLi T H width source low thermal_bound affine_bound",
        rows,
    )


def positive():
    out = []
    for i, (s, a, g, u, t) in enumerate(marker_data()):
        if a != "F" or s != "NC":
            continue
        for kind in ["janaf", "delta", "table"]:
            x = np.array([u, 1 - u])
            T0 = point(s, a, x, "ideal", kind)[0]
            v = R * t * np.log(x)
            df, _ = costs(s, a, t, kind)
            ms = v + df
            rule = np.max(ms)
            solubility = max(0.0, 1 - math.exp(rule / (R * t)))
            # Assume a single regular-liquid coefficient with pure solids
            # to ask for the least positive deviation needed at this point.
            req = min(-ms / (1 - x) ** 2)
            edge = []
            for u0 in np.clip([u - 0.01, u, u + 0.01], 1e-10, 1.0 - 1e-10):
                for t0 in (t - 5.0, t + 5.0):
                    x0 = np.array([u0, 1 - u0])
                    d = phase(s, a, t0, R * t0 * np.log(x0), kind)[0]
                    edge.append(d)
            out.append(
                [
                    kind,
                    i,
                    g,
                    u,
                    t,
                    T0,
                    t - T0,
                    rule,
                    req,
                    solubility,
                    max(edge),
                    min(edge),
                ]
            )
    save(
        "NC_requirements",
        "standard id source xNa T ideal gap max_drive required_regular ideal_substitution closest_drive furthest_drive",
        out,
    )


if __name__ == "__main__":
    capability()
    positive()

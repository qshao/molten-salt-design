"""Enclose the invariant latent heat and compare heating paths on a mole basis."""

import numpy as np
from .data import require
from .properties import Family, intersection, drops
from .thermo import D, R, coeff
from .thermal_path import fusion


def latent_bounds():
    f = Family("shared", mesh=200)
    f.constrain_invariant(".5822", ".5832", intersection(2)[1])
    x = D(".582")
    l, u = f.bounds(f.molar(x))
    a, b = f.bounds(f.h(x, 1) + f.h(x, 0).times(-1))
    require(
        l > -3734 and u < -2443 and a > 409 and b < 2883, "molar or derivative bounds"
    )
    # The endpoint Green function gives a positive weighted average of H''.
    curvature = 2 * 3734 / (x * (1 - x)) + 12 * 1000 * R
    distance = D(".0012")
    require(
        curvature < 131000 and 2883 * distance + curvature * distance**2 / 2 < 4,
        "invariant variation",
    )

    def pure(s, t):
        a, _, c, e, z = coeff[s]
        require(-2 * c * t - e - 2 * z / t**2 > 0, "fusion slope")
        return a - c * t * t - e * t + 2 * z / t

    values = []
    for t in intersection(2):
        for xe in [D(".5822"), D(".5832")]:
            values.append((1 - xe) * pure(0, t) + xe * pure(1, t))
    require(min(values) > 19372 and max(values) < 19390, "fusion standards")
    return dict(
        Hlo=float(l.mid),
        Hhi=float(u.mid),
        slope_lo=float(a.mid),
        slope_hi=float(b.mid),
        fusion_lo=float(min(values)),
        fusion_hi=float(max(values)),
        latent_lo=19372 - 3734 - 4,
        latent_hi=19390 - 2443 + 4,
    )


def heating_path(example, feed=None):
    checked = example.check()
    x, t = checked["xe"], checked["te"]
    z = x if feed is None else feed
    melt = min(z / x, (1 - z) / (1 - x))

    def heat(z):
        return example.properties(z)[0] @ [1 - z, z]

    def standard(z):
        return sum(w * fusion(s, t)[1] for s, w in enumerate((1 - z, z)))

    latent = standard(x) + heat(x)
    first = melt * latent
    full = standard(z) + heat(z)
    tl = example.liquidus(z)
    # Integral of the SI liquid Cp from the invariant to the last crystal.
    cp = (1 - z) * 73.597 + z * (67.693 - 0.00946 * ((t + tl) / 2 - 600))
    total = full + (tl - t) * cp
    require(abs(tl - t) < 1e-6 or total > first, "heating path")
    mass = 74.551 * (1 - z) + 42.394 * z
    return dict(
        xe=x,
        te=t,
        z=z,
        liquidus=tl,
        first_fraction=melt,
        first_Jmol=first,
        residual_Jmol=total - first,
        total_Jmol=total,
        first_Jg=first / mass,
        total_Jg=total / mass,
    )


def loading_sensitivity():
    rows = drops("shared")
    x, y, w, _, _ = np.array(rows, float).T
    mass = 74.551 * (1 - x) + 42.394 * x
    lam = (x[1] - x[0]) / (x[2] - x[0])
    weights = np.array([lam - 1, 1, -lam])
    heat = x * (1 - x) * (-17570 - 377 * x)
    gap = weights @ (y - heat) - abs(weights) @ w
    lo, hi = 110 * 514 * mass[1] / (58.6934 * np.array([132.4, 38.5]))
    t = 1070.51
    pure = np.array([43502, 32318]) + [
        fusion(i, m)[1] for i, m in enumerate([1044, 883])
    ]
    pure += (t - np.array([1044, 883])) * [
        73.597,
        67.693 - 0.00946 * ((t + 883) / 2 - 600),
    ]
    return dict(
        gap_Jmol=gap,
        gap_Jg=gap / mass[1],
        differential_mol=gap / 110,
        low_Jmol=lo,
        high_Jmol=hi,
        pureK=pure[0],
        pureLi=pure[1],
        NBS_Jmol=3130 * 4.184,
        ORNL_Jg=64 * 4.184,
        Korin_fit_Jmol=1000 * (26.95 - 50.2 * 0.587 + 43.06 * 0.587**2),
    )

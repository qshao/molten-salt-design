"""Translate coexistence into activities of neutral salt components.

The entropy inference assumes the fixed mixing heat and pure terminal crystals.
All interval arguments are exact rationals, with LiCl mole fraction on [0,1].
"""

from fractions import Fraction as F
from .data import require
from .thermo import J, R, drive, fusion, iv


def coexistence(s, x, t):
    """Activity and coefficient relative to the pure liquid at the same T."""
    require(s in (0, 1) and 0 < x < 1 and 600 <= t <= 1100, "outside liquidus domain")
    a = iv.exp(-fusion(s, J(t)) / (J(R) * J(t)))
    return a, a / J(x if s else 1 - x)


def reduced(s, x, t):
    """Return minus partial excess entropy divided by R times squared other fraction."""
    require(s in (0, 1) and 0 < x < 1 and 600 <= t <= 1100, "outside liquidus domain")
    return -drive(s, x, t) / J((s - x) ** 2)


def chord(points, ids, s, width=F(2)):
    """Bound the middle reduced entropy minus its linear interpolant.

    Under ordinary melting reduced(s,x,t) increases with temperature.
    A strictly positive lower endpoint excludes every straight line.
    """
    (a, ta), (b, tb), (c, tc) = [points[i] for i in ids]
    require(
        a < b < c and width >= 0, "expected ordered compositions and nonnegative width"
    )
    z = (b - a) / (c - a)

    def edge(d):
        return (
            reduced(s, b, tb + d)
            - J(1 - z) * reduced(s, a, ta - d)
            - J(z) * reduced(s, c, tc - d)
        )

    return edge(-width), edge(width)


def kcl_phase_split(partial, z, t, upper):
    """Molar KCl crystal fraction and liquid LiCl fraction on a stable KCl arm.

    Assumes a convex binary liquid, pure solids and a homogeneous feed of
    overall LiCl fraction z. The upper bracket is a liquid composition.
    Reject LiCl saturation or simultaneous precipitation.
    """
    from scipy.optimize import brentq

    z, t, upper = (F(str(v)) for v in (z, t, upper))
    require(0 < z < upper < 1 and 600 <= t <= 1100, "outside calculation domain")

    def residual(x, s=0):
        x = F(str(x))
        return float(drive(s, x, t).mid) + float(partial(s, x))

    require(residual(z, 1) < 0, "LiCl saturation at feed")
    if residual(z) <= 0:
        return 0.0, float(z)
    require(residual(upper) < 0, "unbracketed KCl saturation")
    x_liq = brentq(residual, float(z), float(upper))
    require(residual(x_liq, 1) < 0, "competing LiCl solid or eutectic")
    return 1 - float(z) / x_liq, x_liq

"""Pointwise ordering-only feasibility at fixed entropy. No parameter fitting."""

from math import exp, log, log1p, tanh
from liquid import Pair, R
from references import LI_NA, LI_K, NA_K


def window(s):
    """Return minimum and upper supremum of Cp for the positive-field two-state model."""
    if not -R * log(2) < s < 0:
        raise ValueError("Entropy outside the open interval for finite positive field")
    lo, hi = 0.0, 48.0
    for _ in range(90):
        y = (lo + hi) / 2
        z = exp(-2 * y)
        entropy = R * (log1p(z) - log(2) + 2 * y * z / (1 + z))
        if entropy > s:
            lo = y
        else:
            hi = y
    variance = 4 * z / (1 + z) ** 2
    d = 1 - y * variance / tanh(y)
    if d <= 0 or abs(entropy - s) > 1e-10 * abs(s):
        raise ArithmeticError("Entropy too close to endpoint for double precision")
    minimum = R * y * y * variance
    return minimum, minimum / d, y, variance


def bounds(s):
    return window(s)[:2]


def reconstruct(t, s, cp, enthalpy):
    """Inversion at one state with known residual entropy, Cp and enthalpy."""
    lower, upper, y, v = window(s)
    if not lower <= cp < upper:
        return None
    m = tanh(y)
    j = t * (1 - lower / cp) / v
    h = t * y - j * m
    u = enthalpy + R * (h * m + j * m * m / 2)
    return h, j, u


def audit():
    print(
        "pair,T_K,S_residual,Cp_residual,lower_inclusive,upper_exclusive,feasible,field_K,coupling_K,offset_J_mol"
    )
    for name, pair in (("LiF-NaF", LI_NA), ("LiF-KF", LI_K), ("NaF-KF", NA_K)):
        for t in (1000, 1176, 1360):
            g, h, c = pair.values(t)
            gv, hv, cv = Pair(0.0, modes=pair.modes).values(t)
            s = (h - g - hv + gv) / t
            cp = c - cv
            lower, upper = bounds(s)
            result = reconstruct(t, s, cp, h - hv)
            fields = ",," if result is None else ",".join(f"{v:.6f}" for v in result)
            print(
                f"{name},{t},{s:.6f},{cp:.6f},{lower:.6f},{upper:.6f},{result is not None},{fields}"
            )


if __name__ == "__main__":
    audit()

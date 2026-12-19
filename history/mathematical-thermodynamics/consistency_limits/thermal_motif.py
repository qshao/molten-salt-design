"""Thermodynamic traces at fixed interaction strength. T in kelvin."""

import numpy as np
from base27 import CENTRAL, FLINAK, R
from environment import spin_limit

REF = 732.9
LAWS = ("flat", "off", "order2", "two_state", "triangle", "ring")
COEFF = 20 * R * FLINAK.motif[1]


def logtrace(t, kind, par=CENTRAL):
    """W, dW/dlogT, d2W/dlogT2. All traces are unnormalized."""
    _, h, j = par
    if kind in ("flat", "off"):
        return 1.0, 0.0, 0.0
    if kind == "order2":
        m, y, v, d = spin_limit(t, h, j)
        dm = -v * y / d
        dy = j / t * dm - y
        dv = -2 * m * dm
        dd = j / t * (v - dv)
        d2m = -(dv * y + v * dy + dd * dm) / d
        return m * m, 2 * m * dm, 2 * (m * d2m + dm * dm)
    if kind == "two_state":
        z = j / t
        m = np.tanh(z)
        return np.log(np.cosh(z)), -z * m, z * m + z**2 * (1 - m * m)
    if kind in ("triangle", "ring"):
        n = 3 if kind == "triangle" else 5
        z = j / (2 * t)
        b = np.tanh(z)
        a = b**n
        ab = n * b ** (n - 1)
        abb = n * (n - 1) * b ** (n - 2)
        r = 1 - b * b
        f = ab / (1 + a)
        fz = f * r
        fzz = (abb / (1 + a) - f * f) * r * r - 2 * b * fz
        return np.log1p(a), -z * fz, z * fz + z * z * fzz
    raise ValueError(kind)


def weight(t, kind, par=CENTRAL):
    a, b, c = logtrace(t, kind, par)
    norm = logtrace(REF, kind, par)[0]
    scale = (kind != "off") / norm
    return a * scale, b * scale, c * scale


def term(x, t, kind, par=CENTRAL):
    """Difference from flat. Excess G, partial G, H, Cp."""
    a, b, k = np.moveaxis(x, -1, 0)
    p = a * b * k**3
    grad = np.stack([b * k**3, a * k**3, 3 * a * b * k**2], axis=-1) - 4 * p[..., None]
    w, d, dd = weight(t, kind, par)
    g = COEFF * t * (w - 1.0)
    return (
        p * g,
        grad * np.asarray(g)[..., None],
        -COEFF * p * t * d,
        -COEFF * p * (d + dd),
    )

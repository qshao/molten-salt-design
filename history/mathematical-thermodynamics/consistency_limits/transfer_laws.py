"""Read-only projections onto RbF and CsF historical reference surfaces.

The constant of integration is explicit. Varying it leaves enthalpies and
fixed-composition heat capacities unchanged.
"""

import numpy as np
from scipy.optimize import brentq
from base27 import LI_K, R, CENTRAL
from cages import GATES, response, spin_limit
from evaluate import fusion
import heavy_transfer as ht

TMK = brentq(lambda t: fusion(t)[2], 950.0, 1220.0)
TM = {j: brentq(lambda t: ht.fusion(j, t)[1], 900.0, 1110.0) for j in (3, 4)}
IND = dict(ht.rules())["induction"]
ALPHAF = 7.9
# (scale, amplitude, use paths)
RULES = {
    "old": ("unit", "zero", False),
    "induction": ("unit", "ind", False),
    "coherent": ("unit", "ind", False),
    "trace": ("unit", "ind", True),
    "dipole": ("unit", "ind", True),
    "Tm": ("melt", "ind", False),
    "Tm_trace": ("melt", "ind", True),
    "finite": ("unit", "finite", False),
    "finite_Tm": ("melt", "finite", False),
    "finite_trace": ("unit", "finite", True),
    "finite_Tm_trace": ("melt", "finite", True),
    "finite_Tm_dipole": ("melt", "finite", True),
    "geometric": ("sqrt", "finite", False),
    "finite_Th": ("anchor", "finite", False),
}
# (effective dimensions, conjugate coordinate, replacement)
ENTROPY = {
    "base": (0, False, False),
    "scalar": (1, False, False),
    "transverse": (2, False, False),
    "field": (3, False, False),
    "moment": (3, True, False),
    "replace": (3, False, True),
    "replace_two": (2, False, True),
}


def ratio(j, key):
    mode = RULES[key][0]
    return {
        "unit": 1.0,
        "melt": TM[j] / TMK,
        "sqrt": (TM[j] / TMK) ** 0.5,
        "anchor": ht.REF[j][1] / 1176.0,
    }[mode]


def refs(j, x):
    # Return H and -S of the historical homogeneous excess surface.
    g, h = ht.prior(j, x, 1000.0)[:2]
    return h, (g - h) / 1000.0


def entropy(j, x, name):
    n, invert, replace = ENTROPY[name]
    stiffness = (1 + ht.ALPHA[j] / ALPHAF) ** (-1 if invert else 1)
    b = 1 - x
    q = 0.5 * R * n * (np.log(x + b * stiffness) - b * np.log(stiffness))
    if replace:
        q -= refs(j, x)[1]
    return q


def geom(j, x):
    w, y = ht.W[[0, j]]
    den = w * x + y * (1 - x)
    rho = 2 * (w + y) * x * (1 - x) / den
    p = x * w / den
    return rho, np.stack([p, 1 - p], axis=-1)


def core(j, x, t, key):
    # Model in reduced temperature, ordered component only. New r computed
    # with heavy shares and normalized at equimolar heavy composition.
    scale = ratio(j, key)
    u = t / scale
    _, h, J = CENTRAL
    _, p = geom(j, x)
    if RULES[key][2]:
        gate = GATES["dipole" if "dipole" in key else "trace"]
        a, b, _, c, _ = response(p, u, gate, True)
        e, f, _, g, _ = response(geom(j, np.asarray(0.5))[1], u, gate, True)
        r = a / e
        d = (b - r * f) / e
        dd = (c - 2 * d * f - r * g) / e
    else:
        r, d, dd = 1.0, 0.0, 0.0
    m, y, v, s = spin_limit(u, h * r, J)
    F = scale * R * (0.5 * J * m * m - u * np.log(np.cosh(y)))
    H = -scale * R * (h * (r - d) * m + 0.5 * J * m * m)
    Cp = R * v / s * (y - h * d / u) ** 2 + R * h * m * (dd - d) / u
    if RULES[key][1] == "ind":
        # Keep the same fixed-frequency shifts only in the induction controls.
        # The scaled control moves the band temperatures as well as h and J.
        for freq, ref in LI_K.modes:
            for k, sign in [(freq, 1.0), (ref, -1.0)]:
                z = k / u
                F += sign * R * t * np.log(-np.expm1(-z))
                H += sign * R * scale * k / np.expm1(z)
                Cp += sign * R * z * z * np.exp(z) / np.expm1(z) ** 2
    return F, H, Cp


PIVOTS = ("base", "middle", "gm", "pure", "heat")


def pivot(j, key):
    tb, th = ht.REF[j]
    li = 1121.3459511275935
    low = min(li, TM[j])
    return dict(
        base=tb,
        middle=(tb + low) / 2,
        gm=(tb * low) ** 0.5,
        pure=(li + TM[j]) / 2,
        heat=th,
    )[key]


def surface(j, x, key, origin="base"):
    """Return callable excess G,H,Cp without a supplementary entropy change."""
    x = np.asarray(x)
    tb, th = pivot(j, origin), ht.REF[j][1]
    h, s = refs(j, x)
    mode = RULES[key][1]
    if mode == "zero":
        return lambda t: (h + s * t, h + 0 * t, 0.0 * x + 0.0 * t)
    f0 = core(j, x, tb, key)[0]
    h0 = core(j, x, th, key)[1]
    amp = h / h0 if mode == "finite" else IND[j] * geom(j, x)[0]
    if key == "coherent":
        amp = IND[j] * h / refs(j, 0.5)[0]

    def at(t):
        f, e, c = core(j, x, t, key)
        return (
            h + s * t + amp * (f - h0 - (t / tb) * (f0 - h0)),
            h + amp * (e - h0),
            amp * c,
        )

    return at


def calculation(j, x, key, ent="base", step=2.0e-4, origin="base"):
    """Five-point stencil differentiates only in composition, at fixed T."""
    x = np.asarray(x)
    xs = x[..., None] + np.arange(-2, 3) * step
    assert np.all(xs >= 0) and np.all(xs <= 1)
    fun = surface(j, xs, key, origin)
    offset = entropy(j, xs, ent)

    def at(t):
        u = np.asarray(t)[..., None]
        f, h, c = fun(u)
        f = f + u * offset
        first = (f[..., 0] - 8 * f[..., 1] + 8 * f[..., 3] - f[..., 4]) / (12 * step)
        second = (
            -f[..., 0] + 16 * f[..., 1] - 30 * f[..., 2] + 16 * f[..., 3] - f[..., 4]
        ) / (12 * step**2)
        return np.stack([f[..., 2], h[..., 2], c[..., 2], first, second])

    return at


def drive(j, x, key, ent="base", carry=True, step=2.0e-4, origin="base"):
    at = calculation(j, x, key, ent, step, origin)
    tb = ht.REF[j][0]

    def shift():
        h, s = refs(j, 0.5)
        diff = surface(j, np.asarray(0.5), key, origin)(tb)[0] - h - s * tb
        return entropy(j, 0.5, ent) + diff / tb

    change = shift() if carry else 0.0

    def force(t):
        g, h, c, gx, gxx = at(t)
        li, other, compound = ht.fusion(j, t)
        u = R * t * np.log(x) + g + (1 - x) * gx
        v = R * t * np.log1p(-x) + g - x * gx
        hp, sp = refs(j, 0.5)
        return np.stack(
            [
                u + li,
                v + other,
                compound + (u + v) / 2 - hp - t * (sp + change) + R * t * np.log(2.0),
            ]
        )

    return force


def liquidus(j, x, key, ent="base", carry=True, origin="base"):
    f = drive(j, x, key, ent, carry, origin=origin)
    lo, hi = 600.0, 1360.0
    assert np.min(f(lo).max(axis=0)) > 0 and np.max(f(hi)) < 0
    for _ in range(37):
        t = (lo + hi) / 2.0
        mask = f(t).max(axis=0) > 0
        lo = np.where(mask, t, lo)
        hi = np.where(mask, hi, t)
    t = (lo + hi) / 2
    return t, f(t).argmax(axis=0)

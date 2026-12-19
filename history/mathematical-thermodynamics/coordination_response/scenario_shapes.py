"""Curve and stability diagnostics for every inherited parameter scenario.

Only the LiF–KF term varies. Keep both other pairs and the ternary term unchanged.
The interval certificate applies to the central coefficients only.
"""

import numpy as np
from probe import R, LI_K, scenarios
from sharing import CENTRAL, thermal
from population import FIXED, ETA, BASE, PURE_CP
from environment import (
    Jet,
    ANCHOR,
    ANCHOR_T,
    distribution,
    generating,
    field_energy,
    spin_limit,
    order,
)
from model import state, outer
from phase import edge
from shapes import reversals
from evaluate import liquidus
from intervals import save


def geometry(x, t):
    w = BASE**ETA
    mass = [Jet(x[:, i], np.eye(4)[i + 1]) for i in range(3)]
    d = sum(a * b for a, b in zip(mass, w))
    a, b, k = [u * v / d for u, v in zip(mass, w)]
    n, c = distribution(t, ANCHOR)

    def gen(y):
        return generating(y, n, c)

    ref = Jet(w[0] / (w[0] + w[2]))
    field = (1 - gen(1 - a) - gen(1 - k) + gen(b)) / (1 - gen(ref) - gen(1 - ref))
    rho = 2 * (w[0] + w[2]) * mass[0] * mass[2] / d
    return rho, field


def background(t, u):
    g, h, cp = np.asarray(LI_K.values(t)) - np.asarray(order(t))
    return g + (u - CENTRAL[0]), h + (u - CENTRAL[0]), cp


def binary_heat(x, t, params):
    """Evaluate the analytic enthalpy and Cp forms over the binary grid."""
    u, h, j = params
    rho, p = geometry(x, t)
    m, _, v, d = spin_limit(t, h * p.v, j)
    a = h * (p.v - p.d[:, 0])
    b = h * (p.h[:, 0, 0] - p.d[:, 0])
    _, bg, bc = background(t, u)
    enthalpy = bg - R * (a * m + j * m * m / 2)
    cp = bc + R * v / d * ((a + j * m) / t) ** 2 + R * m * b / t
    return rho.v * enthalpy, rho.v * cp


def term(x, t, params):
    u, h, j = params
    rho, p = geometry(x, t)
    g, e, cp = background(t, u)
    new = field_energy(t, p * h, j) + Jet.thermal(g, g - e, g - e - t * cp)
    return rho, rho * new


def reference_xx(x, params):
    rho, new = term(x, ANCHOR_T, params)
    old = thermal(ANCHOR_T, 1.0, "contact", params)[0]
    return (new - rho * old).h[..., 1:, 1:]


def ternary(x, t, params, anchor):
    """Return excess heat capacity and amount Hessian including reference."""
    base = state(x, t, FIXED)
    g, _, c = LI_K.values(t)
    rho, new = term(x, t, params)
    xx = base.xx - g * rho.h[:, 1:, 1:] + new.h[..., 1:, 1:] - (t / ANCHOR_T) * anchor
    cp = base.cp - c * rho.v + (new.d[..., 0] - new.h[..., 0, 0]) / t
    return cp, xx


def stability(params, n=14, nt=33):
    # The other two faces have identical restricted properties in every case.
    x = (
        np.array([[i, n - i - k, k] for i in range(1, n) for k in range(1, n - i + 1)])
        / n
    )
    anchor = reference_xx(x, params)
    root = np.sqrt(x)
    scale = outer(root, root)
    minimum = np.inf
    cmin = np.inf
    cmax = -np.inf
    for t in np.linspace(732.9, 1360.0, nt):
        cp, xx = ternary(x, t, params, anchor)
        eig = np.linalg.eigvalsh(np.eye(3) + scale * xx / (R * t))
        minimum = np.minimum(minimum, eig[:, :, 0].min(axis=1))
        total = cp + x @ PURE_CP
        cmin = np.minimum(cmin, total.min(axis=1))
        cmax = np.maximum(cmax, total.max(axis=1))
    return len(x), nt, minimum, cmin, cmax


def run():
    ids, params = scenarios()
    x = edge(np.arange(1, 100) / 100, (0, 2))
    ts = np.unique(np.r_[np.linspace(732.9, 1360.0, 161), 1121.0, 1176.0])
    cp = []
    hturn = []
    zero = np.zeros((len(ids), 1))
    for t in ts:
        enthalpy, heat = binary_heat(x, t, params)
        assert np.all(enthalpy < 0) and np.all(np.isfinite(heat))
        hturn.append(reversals(np.column_stack([zero, enthalpy, zero]).T))
        cp.append(heat)
    cp = np.array(cp)
    hturn = np.array(hturn)
    cturn = reversals(cp)
    peak = ts[cp[:, :, 49].argmax(axis=0)]
    # Check for a single *maximum*, since a turn alone also allows a minimum.
    bad_peak = (cturn != 1) | (cp[0] >= cp[1]) | (cp[-1] >= cp[-2])
    roots = liquidus(x, params, ANCHOR)
    assert np.all(roots[:, 0] > roots[:, 1]) and np.all(roots[:, -1] > roots[:, -2])
    pturn = reversals(roots.T)
    nx, nt, ev, low, high = stability(params)
    cols = zip(
        (hturn != 1).sum(axis=0),
        bad_peak.sum(axis=1),
        cturn.max(axis=1),
        peak,
        cp.min(axis=(0, 2)),
        cp.max(axis=(0, 2)),
        pturn,
        ev,
        low,
        high,
    )
    save(
        "scenario_shapes",
        "i j binary_T binary_x triangle_T triangle_x H_other Cp_other max_Cp_turns "
        "equimolar_peak_K min_excess_binary max_excess_binary liquidus_turns "
        "min_scaled_curvature min_total max_total",
        [
            [*pair, len(ts), len(x), nt, nx, *row]
            for pair, row in zip(ids, cols, strict=True)
        ],
    )


if __name__ == "__main__":
    run()

"""Continuous-in-state analytical enclosures, evaluated in binary64 with guard margins.

Applies to the H-profile candidates, SP pure standards, carried compound.
Interval operations are over real state variables, not directed floating point.
"""

import numpy as np
from numpy.polynomial import Polynomial as Poly
from math import comb, factorial
from scipy.optimize import brentq
from base28 import R, save
from induction import LI, MELT, pivots, thermo, ht
from junctions28 import HEAT, SITES, candidate, energy
from binary import SOLIDS
from shell_entropy import CHANNELS, DESCRIPTORS
from phase_reference import HIST

LOW, HIGH = 700.0, 1360.0
X = Poly([0.0, 1.0])
B = 1 - X
ONE = Poly([1.0])
PARTS = 200
T = np.linspace(LOW, HIGH, 67)


def profile(j):
    if j == 3:
        h = X * B * (-17155 - 6275 * X)
        ms = X * B * (22.166 - 49.002 * B + 33.98 * B**2)
    else:
        h = X * B * (-11050 - 7450 * X - 5525 * X * B)
        ms = 0 * ONE
    return h / h(0.5), ms


def bernstein(f, x, dx):
    """Degree-n Bernstein coefficients of the polynomial on [x,x+dx]."""
    n = f.degree()
    w = [f.deriv(k)(x) * dx**k / factorial(k) for k in range(n + 1)]
    return np.array(
        [
            sum(comb(i, k) / comb(n, k) * w[k] for k in range(i + 1))
            for i in range(n + 1)
        ]
    )


def rational_lower(p, d, sub=PARTS):
    n = max(p.degree(), d.degree())

    def elevate(v):
        return Poly(np.pad(v.coef, (0, n - v.degree())))

    intervals = np.arange(sub) / sub
    a = bernstein(elevate(p), intervals, 1 / sub)
    b = bernstein(elevate(d), intervals, 1 / sub)
    assert b.min() > 1.0e-12
    return (a / b).min()


def entropy(j, law, rule, mode):
    """P*T independent anchor terms q,q',q'' of G/T. The thermal scalar is separate."""
    key, n, s = energy(j, law)
    p, ms = profile(j)
    a, b = (float(w) for w in SITES[rule][[0, j]])
    v = a * X + b * B
    if j == 3:
        assert mode == "retain"
        g0, h0 = pivots(j, key, s)
        tb = ht.REF[j][0]

        def q(t):
            return n * ((g0 - h0) / tb - (thermo(j, key, t, s)[0] - h0) / t)

        f = ms * v**2 + p * (a * X - b * B) ** 2 * (X * q(LI) + B * q(MELT[j]))
        df = f.deriv() * v - 2 * f * v.deriv()
        ddf = df.deriv() * v - 3 * df * v.deriv()
        return lambda x: (f(x) / v(x) ** 2, df(x) / v(x) ** 3), ddf, v**4
    name, channel = mode.split("_")
    desc = DESCRIPTORS[name]
    ratio = float(desc[j] / desc[0])
    A, C = CHANNELS[channel]
    z = 0.5 * R * 2 / (a + b)
    terms = [(A, ratio), (-C, 1 / ratio)]

    def q(x):
        f = g = 0.0
        for m, k in terms:
            linear = a * X + k * b * B
            r = np.log(linear(x) / v(x))
            f = f + z * m * (v(x) * r - b * (1 - x) * np.log(k))
            g = g + z * m * (
                (a - b) * (r - 1) + v(x) * (a - k * b) / linear(x) + b * np.log(k)
            )
        return f, g

    p = 0 * ONE
    d = ONE
    for m, k in terms:
        btm = v * (a * X + k * b * B) ** 2
        p = p * btm - d * (m * z * (a * b * (1 - k)) ** 2)
        d = d * btm
    return q, p, d


def certificate(j, law, rule, mode):
    e = candidate(j, law, rule, mode)
    at = e.excess(np.array(0.5))
    p, ms = profile(j)
    q, dd, den = entropy(j, law, rule, mode)
    qmid = q(0.5)[0]
    # H extremal limits also control G/T.
    g, h, c = at(T)
    assert np.all(np.diff(h) > 0)
    zero = brentq(lambda t: at(t)[1], LOW, HIGH) if h[-1] > 0 else None
    assert h[0] < 0
    ext = [g[0] / LOW - qmid, g[-1] / HIGH - qmid]
    if zero:
        ext.append(at(zero)[0] / zero - qmid)
    F = g / T - qmid
    kmin = min(
        rational_lower(den + X * B / R * (dd + den * p.deriv(2) * a), den)
        for a in [min(ext) - 1.0e-7, max(ext) + 1.0e-7]
    )
    assert kmin > 0.01
    # Bernstein shape checks
    d = p.deriv()
    roots = [
        float(x.real) for x in d.roots() if abs(x.imag) < 1.0e-6 and 0 < x.real < 1
    ]
    assert len(roots) == 1 and d(0) > 0 and d(1) < 0
    xpeak = roots[0]
    xs = np.linspace(0, 1, PARTS + 1)
    # Analytic evaluations of ideal log x and log(1-x) at the maximizing x on each box.
    # The compound has an increasing branch up to .5 then a decreasing one.
    s = SOLIDS[:, None]
    y = np.minimum(np.maximum(s, xs[:-1]), xs[1:])
    A = p(y) + (s - y) * d(y)
    u, v = q(y)
    E = (
        u
        + (s - y) * v
        + R
        * (
            s * np.log(np.where(s == 0, 1.0, y))
            + (1 - s) * np.log(np.where(s == 1, 1.0, 1 - y))
        )
    )
    # Contact H = H0_i + (p+(s_i-x)p') H_mid
    weights = np.array([bernstein(p + (a - X) * d, xs[:-1], 1 / PARTS) for a in SOLIDS])
    lo = weights.min(axis=1)
    hi = weights.max(axis=1)
    std = e.standard()(T)
    # SP pure fusion H: a - c*T^2 - e*T + 2*f/T. Maximal |H'| by triangle.
    slopes = [
        2 * abs(HIST[i, 2]) * HIGH + abs(HIST[i, 3]) + 2 * abs(HIST[i, 4]) / LOW**2
        for i in (0, j)
    ] + [0.0]
    latent = std[:, 1, :-1] - np.array(slopes)[:, None] * np.diff(T)
    hl = h[:-1, None]
    hu = h[1:, None]
    val = (
        latent[:, :, None]
        + np.minimum.reduce([w[:, None, :] * v for w in (lo, hi) for v in (hl, hu)])
        - 0.01
    )
    # D/T upper bound. At lower T use monotonic x on each half.
    upper = (
        std[:, 0, :-1, None] / T[:-1, None]
        + E[:, None, :]
        + A[:, None, :] * F[:-1, None]
    )
    upper = upper + np.maximum(-val, 0) * (1 / T[:-1, None] - 1 / T[1:, None]) + 1.0e-7
    bound = np.where(upper >= 0, val, np.inf)
    floor = bound.min(axis=(1, 2))
    # At 700 K, a lower bound on the upper envelope on each composition box.
    z = xs[1:-1]
    u, v = q(z)
    r = u + (s - z) * v + (p(z) + (s - z) * d(z)) * F[0] + std[:, 0, 0, None] / LOW
    ideal = R * (s * np.log(z) + (1 - s) * np.log1p(-z))
    contact = r + ideal
    np.testing.assert_allclose(e.probe(z)(LOW) / LOW, contact, atol=1.0e-7, rtol=0)
    start = np.column_stack(
        (
            np.array([-np.inf, std[1, 0, 0] / LOW, -np.inf]),
            contact,
            np.array([std[0, 0, 0] / LOW, -np.inf, -np.inf]),
        )
    )
    first = LOW * np.minimum(start[:, 1:], start[:, :-1]).max(axis=0).min()
    # At upper T maximum for each drive is at its own fraction
    last = max(
        std[0, 0, -1], std[1, 0, -1], std[2, 0, -1] + g[-1] - R * HIGH * np.log(2)
    )
    assert floor.min() > 100 and first > 1 and last < -1, (e, floor, first, last)
    # D(x=.5)=0 gives an additional topology check against signs of terminal drives.
    f = e.probe(0.5)
    tc = brentq(lambda t: f(t)[2], LOW, HIGH)
    u, v, _ = f(tc)
    return [
        j,
        law,
        rule,
        mode,
        kmin,
        xpeak,
        p(xpeak),
        h[0],
        h[-1],
        zero or "",
        first,
        last,
        *floor,
        np.sum(upper >= 0),
        upper.size,
        tc,
        u,
        v,
    ]


def focus(j):
    for law in HEAT:
        for rule in ("equal", "noise", "charge"):
            if j == 3:
                yield law, rule, "retain"
            else:
                for mode in ("screen_axial", "volume_axial", "pim_trans"):
                    yield law, rule, mode
        if j == 4:
            yield law, "space", "screen_axial"


def main():
    rows = [certificate(j, *params) for j in (3, 4) for params in focus(j)]
    save(
        "enclosures",
        "j law rule mode k_lower xpeak ppeak Hlo Hhi zero_H Dlow Dhigh L_Li L_M L_AB possible boxes T_eq DLi DM",
        rows,
    )


if __name__ == "__main__":
    main()

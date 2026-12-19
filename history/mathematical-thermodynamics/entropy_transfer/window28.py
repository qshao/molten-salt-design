"""Bounds on shape from a ternary contact, gas pressure, and a proposed solidus."""

from dataclasses import replace
import numpy as np
from scipy.optimize import brentq
from base28 import save, R
from path28 import fields
from pathscores import MAIN
from plane28 import X, N, stress, T3, excess, cost
from vapor_limit import tangent, needed, RANK, U, path
from vapor28 import P, W, T, infer


def ceiling(d, a, t):
    """Upper bound on the smallest normalized curvature on X-NaF."""
    assert d > 0 and a > 0

    def f(y):
        return np.expm1(-d / (R * t * y)) + np.exp(-a / (R * t * y))

    q = brentq(f, 1e-7, 50)
    z = np.exp(-a / (R * t * q))
    return q, z


def along(m, t, z):
    x = X + (N - X) * z[:, None]
    b = m.build(x, True)
    H = np.einsum("i...,i...kl->...kl", fields(m, t)[0], b.hess) + b.chain.calc(t)[2]
    return 1 + z * (1 - z) * ((N - X) @ H @ (N - X)) / (R * t)


def main():
    grid = np.arange(1, 5000) / 5000
    rows = []
    for tag, changes in [
        ("trace", {}),
        ("off", dict(response="off")),
        ("contrast", dict(response="born")),
        ("double", dict(response=RANK)),
        ("compound", dict(middle="D")),
        ("standards", dict(middle="D", reference="D")),
        ("pair", dict(scope="pair")),
        ("shell", dict(response="large:optical:shell")),
    ]:
        c = replace(MAIN, **changes).crust("LNKC")
        for t in (651.75, 659.15, 661.55, 663.95):
            u = along(c.model, t, grid)
            k = path(c, t)[0]
            g0, g, intercept, b, ref, _, _, h = tangent(c, t)
            x = ref + R * t * np.log(U) + (1 - t / T) * h
            m = [needed(U, g0, x + t / T * infer(p)[2], t) for p in (P + W, P, P - W)]
            for hmax in (12000.0, 18000.0, 25000.0, 40000.0):
                d, a = stress(c, t, T3, hmax)[:2]
                q, z = ceiling(d, a, t)
                w = np.array([z])
                E = -R * t * (z * np.log(z) + (1 - z) * np.log1p(-z))
                e = excess(c.model, t, w)[1][0]
                avg = 1 - z * e / E
                margin = (1 - z) * d + z * a - avg * E
                np.testing.assert_allclose(margin, (q - avg) * E, atol=1.0e-6)
                f = cost(c, t, w)
                assert f[-1] < 0 and f[-2] > 0
                rows.append(
                    [
                        tag,
                        t,
                        hmax,
                        d,
                        a,
                        q,
                        z,
                        avg,
                        margin,
                        grid[u.argmin()],
                        u.min(),
                        u.max(),
                        g0,
                        h,
                        *m,
                        *[j / q for j in m],
                        k.max(),
                        k.max() / u.min(),
                        needed(U, intercept, b, t),
                        f[0],
                        f[4][0],
                    ]
                )
    save(
        "window",
        "model T Hmax delta a k_ceiling z k_secant gap_granted at_low min_N max_N g0 Hbar M_min M_mid M_max ratio_min ratio_mid ratio_max max_C ratio_grid M_tangent face gap_at_z",
        rows,
    )


if __name__ == "__main__":
    main()

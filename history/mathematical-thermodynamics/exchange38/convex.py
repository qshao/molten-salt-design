"""Convex solid exclusion using positive quadrature and exact rational inequalities."""

from fractions import Fraction as Q
from math import comb, factorial
from scipy.special import roots_jacobi
from core import DATA, R, save
from solids36 import HENRY


def gauss(v, n):
    # P proportional to the nth polynomial orthogonal on [0,1] with weight t.
    p = [Q((-1) ** k * comb(n, k) * comb(n + k + 1, n)) for k in range(n + 1)]
    assert all(sum(c / (k + j + 2) for k, c in enumerate(p)) == 0 for j in range(n))
    # Interpolate 1/t + v/(1-vt) at its roots, integrate the interpolant exactly.
    # (1-P(t)/P(0))/t gives the first interpolant.
    a = -sum(p[k] / (p[0] * (k + 1)) for k in range(1, n + 1))
    # v(1-P(t)/P(1/v))/(1-vt) gives the second.
    den = sum(c / v**k for k, c in enumerate(p))
    r = Q(0)
    b = Q(0)
    for k, c in enumerate(p):
        r = v * r + v * (int(k == 0) - c / den)
        b += r / (k + 2)
    assert r == 0
    exact = v * (a + b)
    nodes, w = roots_jacobi(n, 0, 1)
    t = (1 + nodes) / 2
    assert min(w) > 0
    assert abs(float(exact) - float(v) * sum(w / (4 * t * (1 - float(v) * t)))) < 1e-12
    return exact


def run():
    q = DATA[524]
    assert q.x == (0.21, 0.05, 0.74) and q.t == 894.15
    h = Q(str(HENRY["NK"][1]))
    rows = []
    for dx in [0, 1, 2, 5]:
        v = Q(74 - dx, 79 + dx)
        log_upper = -sum(v**k / k for k in range(1, 241))
        for n in range(1, 7):
            cap = log_upper + gauss(v, n)
            for dt in [0, 10, 20]:
                y = h / (Q(str(R)) * (Q("894.15") + dt))
                u = 1 / sum(y**k / factorial(k) for k in range(26))
                assert u < Q(str(HENRY["NK"][2]))
                lower = -u - u * u / (2 * (1 - u))
                rows.append(
                    dict(
                        dx_points=dx,
                        dt=dt,
                        n=n,
                        max_degree=2 * n + 1,
                        max_RK_order=2 * n - 1,
                        v_min=float(v),
                        K_upper=float(cap),
                        K_required_lower=float(lower),
                        gap=float(lower - cap),
                        excluded=int(cap < lower),
                    )
                )
                if n <= 3 or (n == 4 and dx <= 2) or (n == 5 and dx == 0 and dt <= 10):
                    assert cap < lower
    save("convex_polynomial", rows)


if __name__ == "__main__":
    run()

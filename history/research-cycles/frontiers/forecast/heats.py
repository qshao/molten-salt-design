"""Exact finite heat-of-mixing contrasts and smoothest enthalpy witness."""

from certify_basin import F, D, J, I, iv, area, OUT
from fractions import Fraction
from itertools import product
from math import comb
import csv

X = [F(250, 999), D(".595"), D(".749")]
H = [-2830, -3520, -3040]
U = [130, 150, 50]
T = [D("1070.41"), D("1070.51"), D("1070.39")]


def dot(x, y):
    return sum(u * v for u, v in zip(x, y))


def det(a, b, c):
    return dot(c, cross(a, b))


def cross(a, b):
    return [a[i] * b[j] - a[j] * b[i] for i, j in ((1, 2), (2, 0), (0, 1))]


def ratios(x, y):
    return [h / (v * (1 - v)) for v, h in zip(x, y)]


def wt(x):
    p = (x[1] - x[0]) / (x[2] - x[0])
    return ratios(x, [p - 1, 1, -p])


def extreme(scale):
    return [h + s * scale * w for h, w, s in zip(H, U, [1, -1, 1])]


def bounds(dx):
    x = [I([J(u - dx).a, J(u + dx).b]) for u in X]
    h = extreme(F(1))
    a, b, c = x
    (b - a) / (c - a)
    qa, qb, qc = ratios(x, map(J, h))
    slope = (qc - qa) / (c - a)
    s = [u * (2 * v - 1) / (v * (1 - v)) for u, v in zip((qa, qb, qc), x)]
    # Minimum chord discrepancy over independent perturbations.
    assert s[0] > slope and s[1] < slope and s[2] < slope, (slope, s)
    return dot(wt([X[0] + dx, X[1] + dx, X[2] - dx]), h)


def check_cubic():
    a = wt(X)
    d = dot(a, H)
    e = dot(list(map(abs, a)), U)
    r = d - e
    den = dot(list(map(abs, a)), [abs(t - T[1]) for t in T])
    print(
        "chord, allowance, residual, scale, additive, common, comp, Cp",
        *map(
            float,
            (
                d,
                e,
                r,
                d / e,
                r / sum(map(abs, a)),
                r / abs(sum(a)),
                r / abs(dot(a, X)),
                r / den,
            ),
        ),
    )
    grid = []
    for dx in [
        D(v) for v in [0, 0.0005, 0.001, 0.002, 0.003, 0.004, 0.00429, 0.00430, 0.005]
    ]:
        v = bounds(dx)
        grid.append(dict(dx=float(dx), residual=float(v)))
    print(grid)
    with (OUT / "heat_assay.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(grid[0]))
        w.writeheader()
        w.writerows(grid)
    # Negative quadratic coefficient for H/[x(1-x)].
    print("quadratic factor at most", float(-r / ((X[1] - X[0]) * (X[2] - X[1]))))
    assert r > 207 and bounds(D(".004")) > 0 and bounds(D(".005")) < 0


def join(x, m):
    return [(abs(y - m) ** 3 - (1 - y) * m**3 - y * (1 - m) ** 3) / 6 for y in x]


def kernel(x, u):
    return [(max(F(), y - u) ** 2 - y * (1 - u) ** 2) / 2 for y in x]


def smooth(x, scale):
    z = [y * (y - 1) / 2 for y in x]
    # A strictly feasible density at the shrunken widths supplies an upper limit.
    h = extreme(scale)
    eps = D(".000000000001")
    q = extreme(scale - eps)
    a, b = x[:2]

    def test(t):
        return det(z, join(x, t), q)

    sign = test(a)
    assert sign * test(b) < 0
    for _ in range(90):
        m = (a + b) / 2
        if sign * test(m) < 0:
            b = m
        else:
            a = m
    m = (a + b) / 2
    y = join(x, m)
    k = (q[0] * y[1] - q[1] * y[0]) / (z[0] * y[1] - z[1] * y[0])
    L = (q[0] - z[0] * k) / y[0]
    v = [k * u + L * w for u, w in zip(z, y)]
    assert k > 0 and L > 0 and all(abs(a - b) <= scale * w for a, b, w in zip(v, H, U))
    # Rational dual for third derivative.
    w = cross(z, kernel(x, m))
    if w[1] < 0:
        w = [-v for v in w]
    assert w[0] < 0 and w[1] > 0 and w[2] < 0 and dot(w, z) == 0

    def val(t):
        return dot(w, kernel(x, t))

    xs = [F(), x[0], m, x[1], x[2], F(1)]
    norm = sum(area(a, b, val(a), val((a + b) / 2), val(b)) for a, b in zip(xs, xs[1:]))
    lower = dot(w, h) / norm
    assert 0 < L - lower < D(".00001"), float(L - lower)
    return dict(
        x0=float(x[0]),
        scale=float(scale),
        lower=float(lower),
        upper=float(L),
        min_k=float(k),
        switch=float(m),
        gap=float(L - lower),
    )


def run():
    check_cubic()
    d = [
        smooth([a, *X[1:]], D(s)) for a, s in product([X[0], D(".251")], [1, 0.5, 0.1])
    ]
    with (OUT / "heat_shape.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(d[0]))
        w.writeheader()
        w.writerows(d)
    for z in d:
        print(z)


if __name__ == "__main__":
    run()

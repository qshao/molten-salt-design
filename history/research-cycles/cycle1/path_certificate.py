"""Interval enclosures of the condition number on curved ternary paths.

Two independent model equations. Compare interval Hessians to numerical
thermodynamic derivatives evaluated through the archived potential interfaces.
"""

from functools import lru_cache
from fractions import Fraction as F
from itertools import product
import numpy as np
from mpmath import iv
from context40 import R, OUT, MODEL, sp, save, read
from angles import item, coordinates, scalar, numbers, lower
from verify_branch import C, k, D, V, thermal, num

iv.dps = 40
M = range(3)


def upper(x):
    return float(np.nextafter(float(x.b), np.inf))


def mat(x, t, name):
    rt = num(R) * num(t)
    if name == "SP":
        z = scalar(0)
        a = (-355 + scalar("2.541") * num(t)) / rt
        b = (2314 + 2718 * (x[0] - x[2])) / rt
        c = 2028 / rt
        return [[2718 * x[2] / rt, a, b], [a, z, c], [b, c, -2718 * x[0] / rt]]
    assert name == "Study38"
    W = thermal(t)
    q = num(k[1]) + sum(x[i] * (num(k[i]) - num(k[1])) for i in M)
    r = 5 + sum(x[i] * num(k[i]) * (num(D[i]) - 5) for i in M) / q
    v = [
        (num(k[i]) * (num(D[i]) - 5) - num(k[1]) * (num(D[1]) - 5))
        + (num(k[1]) - num(k[i])) * (r - 5)
        for i in M
    ]
    e = [iv.exp(-12 * y) for y in x]
    p = [1 - y for y in e]
    Z = 1 + V * p[0] * p[1] * p[2]
    bias = 6 * iv.ln(scalar(F(6, 5)))
    H = [[scalar(0)] * 3 for _ in M]
    for i, j in product(M, repeat=2):
        val = (
            W[i, j]
            - v[i] * v[j] / (6 * q)
            + 2 * (x[i] * num(C[i, j]) + x[j] * num(C[j, i]))
        ) / rt
        if i == j:
            u = 12 * e[i] * V * p[(i + 1) % 3] * p[(i + 2) % 3] / Z
            val += u * (12 + u) / 6 + 2 * sum(x[l0] * num(C[i, l0]) for l0 in M) / rt
        else:
            val += p[3 - i - j] * (-24) * V * e[i] * e[j] / (Z**2) + bias * x[3 - i - j]
        H[i][j] = val
    return H


# On the basis e1-e3, e2-e3 the determinant of the ideal metric is 1/prod(x).
# tr(M^-1 H) can also be computed via the full simplex covariance.
def ratio(x, t, name):
    h = mat(x, t, name)
    a = h[0][0] + h[2][2] - 2 * h[0][2]
    b = h[0][1] + h[2][2] - h[0][2] - h[1][2]
    c = h[1][1] + h[2][2] - 2 * h[1][2]
    tr = (
        x[0] * x[2] * a
        + x[1] * x[2] * c
        + x[0] * x[1] * (h[0][0] + h[1][1] - 2 * h[0][1])
    )
    det = x[0] * x[1] * x[2] * (a * c - b * b)
    disc = tr**2 - 4 * det
    val = iv.sqrt(disc.b)
    if not 2 + tr.a > val:
        return iv.mpf("+inf")
    return (2 + tr.a + val) / (2 + tr.a - val)


def point(z, h, j):
    v = iv.exp(-2 * z)
    u = iv.mpf([(((1 - v.b) / (1 + v.b)) ** 2).a, (((1 - v.a) / (1 + v.a)) ** 2).b])
    p = [None] * 3
    p[j] = u
    p[(j + 1) % 3] = (1 - u) * iv.sin(h) ** 2
    p[(j + 2) % 3] = (1 - u) * iv.cos(h) ** 2
    return p


def compare(x, t, name):
    y = numbers(x)
    assert abs(sum(y) - 1) < 1.0e-12
    A = np.array([[float(q.mid) for q in row] for row in mat(x, t, name)])
    p = np.array([[1.0, 0.0], [0.0, 1.0], [-1.0, -1.0]])
    fun = MODEL if name == "Study38" else sp

    def mu(v):
        return fun("NKC", "F", v, float(t)) / (R * float(t)) - np.log(v)

    numeric = np.array([(mu(y + 1e-6 * d) - mu(y - 1e-6 * d)) / (2.0e-6) for d in p.T])
    diff = float(np.max(abs(p.T @ A @ p - numeric @ p)))
    assert diff < 2e-8
    return diff


@lru_cache(None)
def path(i, l0, j, px, w, t, name, n):
    b, _ = item(i, px, px, 0, w)
    a, _ = item(l0, px, px, 0, w)
    z0, h0 = coordinates(b, j)
    z1, h1 = coordinates(a, j)
    maxi = 0.0
    residual = 0.0
    for step in range(n):
        u = iv.mpf([step, step + 1]) / n

        def lerp(v0, v1):
            return iv.mpf(
                [
                    min(((1 - z) * v0 + z * v1).a for z in (u.a, u.b)),
                    max(((1 - z) * v0 + z * v1).b for z in (u.a, u.b)),
                ]
            )

        x = point(lerp(z0, z1), lerp(h0, h1), j)
        maxi = max(maxi, upper(ratio(x, t, name)))
        if px == 0 and not w and step % 8 == 0:
            y = point(z0 + u.mid * (z1 - z0), h0 + u.mid * (h1 - h0), j)
            residual = max(residual, compare(y, t, name))
    return maxi, residual if px == 0 and not w else ""


def run():
    data = []
    sums = []
    for panel in ["angle", "plot"]:
        paths = read(OUT / (panel + "_paths.csv"))
        for r in read(OUT / (panel + "_bounds.csv")):
            i = int(r["target"])
            px = int(float(r["px"]))
            py = int(float(r["py"]))
            w = F(r["ratio_dx"])
            if px != py or float(r["table_dx"]) or not r["necessary_ratio"]:
                continue
            v = [q for q in paths if all(q[k] == r[k] for k in list(r.keys())[:6])]
            assert len(v) == 3
            b = item(i, px, px, 0, w)[1]
            a = max(item(int(q["liquid_feed"]), px, px, 0, w)[1].b for q in v)
            t = F(float(((a + b.a) / 2).mid)).limit_denominator(10**6)
            gap = min(lower(b - scalar(t)), lower(scalar(t) - a))
            assert gap > 10
            for name in ("Study38", "SP"):
                intervals = []
                for q in v:
                    j = "NKC".index(q["host"])
                    k = int(q["liquid_feed"])
                    mx, err = path(i, k, j, px, w, t, name, 64)
                    bound = float(q["composition_bound"])
                    intervals.append((mx, bound))
                    data.append(
                        dict(
                            panel=panel,
                            model=name,
                            target=i,
                            px=px,
                            ratio_width=float(w),
                            T_K=float(t),
                            feed=k,
                            axis=q["host"],
                            upper_kappa=mx,
                            necessary_kappa=bound,
                            excluded=int(mx < bound),
                            derivative_check=err,
                        )
                    )
                sums.append(
                    dict(
                        panel=panel,
                        model=name,
                        target=i,
                        px=px,
                        ratio_width=float(w),
                        T_K=float(t),
                        min_gap=gap,
                        max_upper=max(q[0] for q in intervals),
                        min_required=min(q[1] for q in intervals),
                        excluded=int(all(u < v for u, v in intervals)),
                    )
                )
    save(OUT / "path_enclosures.csv", data)
    save(OUT / "path_verdict.csv", sums)
    for r in sums:
        if r["panel"] == "plot" and r["ratio_width"]:
            print(*r.values())


if __name__ == "__main__":
    run()

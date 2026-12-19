"""Form-free liquidus ordering test via ideal-mixing angular coordinates.

Compute an outward bound on the Hessian condition number that must be
exceeded on one path to satisfy the reported endpoint order. No temperature
derivative assumption on the liquid Gibbs function. Uses partial order of
upper endpoints only, with a single final-melting interval at each feed.
"""

from fractions import Fraction as F
from functools import lru_cache

import numpy as np
from mpmath import iv
from context40 import OUT, DATA, INPUT, read, save, base_H, tangent, correction, OPS
from branch import PAIRS

iv.dps = 45
AXES = {q["panel"]: q for q in read(INPUT / "iso_axes.csv")}
POINTS = [
    q
    for q in read(INPUT / "iso_pixels.csv")
    if q["panel"] in ["10a", "10b"] and q["event"] == "upper"
]
CUTS = {
    750: [("N", 15, 0), ("NK", 752, 1), ("KC", 749, 2)],
    751: [("N", 754, 0), ("NK", 752, 1), ("KC", 15, 2)],
}


def scalar(x):
    x = F(x)
    return iv.mpf(x.numerator) / x.denominator


def box(c, width):
    return scalar(c) + iv.mpf([-1, 1]) * scalar(width)


def ratio_gate(a, b):
    if a <= 0:
        return scalar(1)
    if b == 0:
        return iv.mpf("+inf")
    z = a / b
    return (z + iv.sqrt(1 + z * z)) ** 2


def numbers(x):
    return np.array([float(v.mid) for v in x])


def lower(x):
    return float(np.nextafter(float(x.a), -np.inf))


@lru_cache(None)
def item(i, px=0, py=0, table=0, rwidth=0, ty=0):
    if i == 15:
        xx = [box(F(m, 100), table) for m in (24, 21, 55)]
        temp = box("851.2", ty)
    else:
        symbol = POINTS[i - 749]
        axes = AXES[symbol["panel"]]
        left, right, top, bottom, high, low, r = map(
            F, [axes[k] for k in ["x0", "x1", "y0", "y1", "high", "low", "ratio"]]
        )
        n = (box(symbol["px"], px) - scalar(left)) / scalar(right - left)
        ratio = box(r, rwidth)
        c = (1 - n) / (1 + ratio)
        xx = [n, c * ratio, c]
        temp = scalar(high) - (box(symbol["py"], py) - scalar(top)) * scalar(
            (high - low) / (bottom - top)
        )
    assert min(v.a for v in xx) > 0
    if (px, py, table, rwidth, ty) == (0, 0, 0, 0, 0):
        assert np.max(abs(numbers(xx) - DATA[i].x)) < 1e-12
        assert abs(float(temp.mid) - DATA[i].t) < 1e-10
    return xx, temp


def coordinates(x, j):
    u = iv.sqrt(x[j])
    z = iv.ln((1 + u) / (1 - u)) / 2
    th = iv.atan2(iv.sqrt(x[(j + 1) % 3]), iv.sqrt(x[(j + 2) % 3]))
    return z, th


def direction(b, a, j, cap):
    z0, h0 = coordinates(b, j)
    z1, h1 = coordinates(a, j)
    dz = z1 - z0
    dh = h1 - h0
    if not dz > 0:
        return None, 0
    # Logarithmic radius and polar angle are locally conformal. Relative
    # to the j axis, all trial solid rays are between 0 and -atan(rho).
    # A nonzero solute is always the last component in cyclic order.
    if not cap:
        return ratio_gate(dz.a, abs(dh).b), 0
    if not dh < 0:
        return None, 0
    c = scalar(cap)
    u = iv.sqrt(a[j].b)
    if not 1 - c - u * u > 0:
        return None, 0
    rho = c * u * iv.sin(h0.b) / (iv.cos(h0.b) * (1 - c - u * u))
    if rho <= abs(dh) / dz:
        return ratio_gate(dz.a, abs(dh).b), 1
    # Endpoint interpolation works also if the mixture cone tilts beyond
    # the path angle. Bound its furthest angular separation explicitly.
    rlo = abs(dh).a / dz.b
    rhi = abs(dh).b / dz.a
    tilt = (rho.b - rlo) / (1 + rho.b * rlo)
    worst = max(tilt.b, rhi.b)
    return ratio_gate(scalar(1), worst), 2


def pathscan(b, a, j, T):
    z0, h0 = [float(v.mid) for v in coordinates(b, j)]
    z1, h1 = [float(v.mid) for v in coordinates(a, j)]
    ratios = []
    order = [j, (j + 1) % 3, (j + 2) % 3]
    for r in np.linspace(0.0, 1.0, 161):
        v = np.tanh(z0 + r * (z1 - z0))
        h = h0 + r * (h1 - h0)
        x = np.zeros(3)
        x[order] = [v * v, (1 - v * v) * np.sin(h) ** 2, (1 - v * v) * np.cos(h) ** 2]
        d = tangent(x)
        H = base_H("NKC", "F", x, T, "V12") + correction("NKC", "F", x, OPS)[2]
        e = 1 + np.linalg.eigvalsh(d.T @ H @ d)
        assert e[0] > 0
        ratios.append(e[-1] / e[0])
    return max(ratios)


def test(i, px=0, py=0, table=0, rwidth=0, ty=0, cuts=CUTS):
    scenario = dict(
        target=i,
        px=float(px),
        py=float(py),
        table_dx=float(table),
        ratio_dx=float(rwidth),
        table_dT=float(ty),
    )
    x, t = item(i, px, py, table, rwidth, ty)
    values = []
    for k, l0, j in cuts[i]:
        y, u = item(l0, px, py, table, rwidth, ty)
        cap = 0 if k == "N" else PAIRS[k][-1]
        if cap:
            assert PAIRS[k][:2] == ((j + 2) % 3, j)
        bound, method = direction(x, y, j, cap)
        delta = t - u
        nom = (px, py, table, rwidth, ty) == (0, 0, 0, 0, 0)
        mx = pathscan(x, y, j, float(t.mid) - 10) if nom else ""
        values.append(
            dict(
                **scenario,
                branch=k,
                liquid_feed=l0,
                host="NKC"[j],
                solute_cap=float(cap),
                deltaK_lower=lower(delta),
                composition_bound=lower(bound) if bound is not None else "",
                cone_test=method,
                order_robust=int(delta.a > 20),
                study38_sample_ratio=mx,
            )
        )
    gap = min(q["deltaK_lower"] for q in values)
    available = gap > 20 and all(q["composition_bound"] for q in values)
    b = min(q["composition_bound"] for q in values) if available else ""
    return values, dict(
        **scenario,
        min_deltaK=gap,
        necessary_ratio=b,
        lower_bound_peak_if_below_ratio=gap / 2 if available else "",
    )


def run():
    summary = []
    paths = []
    for i in CUTS:
        for px, py in [
            (0, 0),
            (1, 0),
            (2, 0),
            (3, 0),
            (0, 1),
            (0, 2),
            (0, 3),
            (1, 1),
            (2, 2),
            (3, 3),
        ]:
            for table, rwidth, ty in [
                (0, 0, 0),
                (F(5, 1000), 0, F(1, 20)),
                (F(5, 1000), F(5, 10000), F(1, 20)),
            ]:
                p, s = test(i, px, py, table, rwidth, ty)
                paths.extend(p)
                summary.append(s)
    save(OUT / "angle_paths.csv", paths)
    save(OUT / "angle_bounds.csv", summary)
    plots = {
        750: [("N", 752, 0), ("NK", 752, 1), ("KC", 749, 2)],
        751: [("N", 754, 0), ("NK", 752, 1), ("KC", 749, 2)],
    }
    table = []
    plotted = []
    for i in plots:
        for p in range(5):
            for w in [0, F(1, 2000)]:
                v, b = test(i, p, p, rwidth=w, cuts=plots)
                table.append(b)
                plotted.extend(v)
    save(OUT / "plot_bounds.csv", table)
    save(OUT / "plot_paths.csv", plotted)
    for q in summary:
        if not q["table_dx"]:
            print(*q.values())


if __name__ == "__main__":
    run()

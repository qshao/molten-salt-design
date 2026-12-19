"""Directed interval test under digitization ranges. Study 38 plus shell.

Test the lowest possible cold endpoint for B across the vertical uncertainty.
The paired support formula can test a contradiction directly against the
necessary amount. A scalar search proposes multipliers. Directed inequalities verify them.
"""

from fractions import Fraction as F
from math import comb
from itertools import product
import numpy as np
from mpmath import iv
from context41 import R, OUT, save
from compartment import bound
from check_compartment import upper
from verify_branch import (
    A,
    T,
    U,
    num,
    unit,
    CUT,
    fusion,
    thermal,
    D,
    k,
    C,
    Jet,
    V,
)

iv.dps = 32


def pure(x, t, i):
    y = [Jet(z, num(int(i == j)) - z) for j, z in enumerate(x)]
    rt = num(t) * num(R)
    g = sum(z * z.log() for z in y) * rt
    w = thermal(t)
    for a, b in product(range(3), repeat=2):
        g += y[a] * y[b] * (w[a, b] / 2) + y[a] * y[a] * y[b] * num(C[a, b])
    # Center the radial coordinate to avoid interval dependency.
    q = sum(y[a] * num(k[a]) for a in range(3))
    b = sum(y[a] * (num(k[a]) * (num(D[a]) - 5)) for a in range(3))
    h = sum(y[a] * (num(k[a]) * (num(D[a]) - 5) ** 2) for a in range(3))
    g += (h + b * b * q.inv() * (-1)) * num(F(1, 12))
    p = Jet(V)
    for z in y:
        p *= 1 + (z * (-12)).exp() * (-1)
    g += (p + 1).log() * (-rt / 6) + y[0] * y[1] * y[2] * (6 * rt * iv.ln(num(F(6, 5))))
    return 6 * (g.x + g.d + fusion(t)[i]) / rt


def entry(phase):
    if phase in CUT:
        i, j, p, c = CUT[phase]
        return tuple(c * a + (1 - c) * b for a, b in zip(unit(i), unit(j))), p * c
    return unit("NKC".index(phase)), 0


def construct(n, a, b, H, t, cap):
    h = iv.exp(-num(H) / num(R) * num(1 / U - 1 / t))
    rows = []
    for i in range(1, n - 1):
        for j in range(1, n - i):
            powers = (i, j, n - i - j)

            def terms(x):
                p = num(comb(n, i) * comb(n - i, j) * cap)
                d = []
                for z, l in zip(x, powers):
                    p *= z**l
                    d.append(l / z - n)
                return p, d

            rows.append((*terms(a), *terms(b)))
    return rows, h


def proof(n, a, b, H, t, cap, grid):
    mid = lambda x: np.array([float(z.mid) for z in x])
    rows, h = construct(n, a, b, H, t, cap)
    _, w = bound(
        n, cap, H, float(U), float(t), mid(a) / sum(mid(a)), mid(b) / sum(mid(b)), grid
    )

    # Bounds for actual Z1/Z2, initially crude. Refine by bisection.
    def limit(sign):
        low = 0.0
        high = 1.0 + cap
        for _ in range(16):
            test = (low + high) / 2
            v = sign * num(1 - test) + sum(
                upper(p * sign, -sign * num(test) * r, h) for p, _, r, _ in rows
            )
            if v.b >= 0 if sign == 1 else v.b < 0:
                low = test
            else:
                high = test
        return num(low if sign < 0 else high)

    lo, hi = limit(-1), limit(1)
    assert lo > 0 and hi >= lo
    g = [pure(a, U, i) - pure(b, t, i) for i in range(3)]
    results = {}
    for phase in ["N", "K", "C", "NK", "KC"]:
        y, pen = entry(phase)

        def dot(z):
            return sum(num(u) * v for u, v in zip(y, z) if u)

        need = dot(g) - 6 * num(pen) / num(R) * num(1 / U - 1 / t)
        items = [(p, dot(d), r, dot(e)) for p, d, r, e in rows]
        block = [r for r in w if r["phase"] == phase]
        margin = iv.mpf(100)
        for l, r in enumerate(block):
            c = num(r["c"])
            left = lo if l == 0 else num(r["lo"])
            right = hi if l == grid - 1 else num(r["hi"])
            assert left < right
            m = (left + right) / 2
            for z in (left, right):
                v = iv.ln(m) + (z - m) / m - need
                residual = (
                    v
                    + c * (1 - z)
                    + sum(
                        upper(p * (v + c + d), -z * r * (c + e), h)
                        for p, d, r, e in items
                    )
                )
                margin = min(margin, -residual.b)
        results[phase] = float(margin) - 1e-10
    return results


def cell(n, H, cap, px, lo, hi, grid=4):
    t = T - F(px * 500, 408)
    f = iv.mpf(
        [num(F(233, 921) + lo * F(2, 921)).a, num(F(233, 921) + hi * F(2, 921)).b]
    )
    r = iv.mpf([".3815", ".3825"])
    a = tuple(map(num, A))
    b = (f, (1 - f) * r / (1 + r), (1 - f) / (1 + r))
    return dict(
        n=n,
        H=H,
        cap=cap,
        px=px,
        xlo=float(lo),
        xhi=float(hi),
        T=float(t),
        **proof(n, a, b, H, t, cap, grid),
    )


def run(n, H, cap, px, depth=7):
    record = []

    def recur(x, y, v):
        r = cell(n, H, cap, px, x, y)
        s = min(r[k] for k in ["N", "K", "C", "NK", "KC"])
        if s <= 0 and v < depth:
            recur(x, (x + y) / 2, v + 1)
            recur((x + y) / 2, y, v + 1)
        else:
            record.append(dict(**r, success=int(s > 0), depth=v))

    recur(F(-px), F(px), 0)
    print(n, H, cap, px, len(record), sum(q["success"] for q in record), flush=True)
    return record


if __name__ == "__main__":
    trial = []
    for n, H, c, p in [
        (12, 0, 6, 4),
        (12, 10000, 6, 4),
        (24, 0, 6, 2),
        (24, 10000, 6, 1),
    ]:
        trial.extend(run(n, H, c, p, 6))
        save(OUT / "shell_box.csv", trial)

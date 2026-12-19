"""Exact rational interval checks on re-read historical plot symbols.

Each calibrated center has independent +/- px in both coordinates.
The larger 'scale' case also perturbs the four ordinate calibrations
and both x calibration coordinates. Enumerate extrema of the monotone ratios.
"""

from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from historical import PANELS
from context41 import save, OUT


@lru_cache(None)
def ranges(src, x, delta, scale):
    marks, cal = PANELS[src]
    [(p, q)] = [(u, v) for xx, u, v, *_ in marks if x == xx]
    left, right, b1, b2, t1, t2, lo, hi = map(F, cal)
    span = F(7, 10) if src == "2548" else F(1)
    xs = []
    ts = []
    # All points lie inside x frame except possibly x=0.70 for the 2548 local span.
    for i, j in product([-delta, delta], repeat=2):
        for dx1, dx2 in product(sorted({-scale, scale}), repeat=2):
            u = (p + i - left - dx1) / (right + dx2 - left - dx1)
            xs.append(u * span)
            # At fixed u the ordinate increases in both interpolated frame y values.
            for sign in [-1, 1]:
                y = sign * scale * (abs(1 - u) + abs(u))
                b = b1 + (b2 - b1) * u + y
                t = t1 + (t2 - t1) * u + y
                assert t < q + j < b
                ts.append(F(27315, 100) + lo + (hi - lo) * (b - q - j) / (b - t))
    return min(xs), max(xs), min(ts), max(ts)


def compare():
    rows = []
    for a, b, c in [
        (("2548", 0.55), ("2548", 0.60), ("1170", 0.62)),
        (("1170", 0.62), ("2548", 0.65), ("1170", 0.67)),
    ]:
        for d, k in [
            (0, 0),
            (2, 0),
            (4, 0),
            (4, 1),
            (4, 2),
            (6, 1),
            (8, 0),
            (8, 1),
            (8, 2),
            (10, 2),
            (12, 2),
        ]:
            p, q, r = (ranges(*v, d, k) for v in (a, b, c))
            assert p[0] > F(1, 2)
            fixed_x = p[1] < q[0] and q[1] < r[0]
            gap = q[2] - max(p[3], r[3])
            if d == 4 and k == 1:
                assert fixed_x and gap > 20
            rows.append(
                dict(
                    a=a[1],
                    b=b[1],
                    c=c[1],
                    symbol_px=d,
                    axis_px=k,
                    left_min=float(p[0]),
                    left_max=float(p[1]),
                    middle_min=float(q[0]),
                    middle_max=float(q[1]),
                    right_min=float(r[0]),
                    right_max=float(r[1]),
                    middle_floor=float(q[2]),
                    left_ceiling=float(p[3]),
                    right_ceiling=float(r[3]),
                    separated=int(fixed_x),
                    floor_num=gap.numerator,
                    floor_den=2 * gap.denominator,
                    min_peak=float(gap / 2) if fixed_x else "",
                    excludes=int(fixed_x and gap >= 20),
                )
            )
    save(OUT / "archive_order.csv", rows)
    return rows


if __name__ == "__main__":
    for c in compare():
        print(c["b"], c["symbol_px"], c["axis_px"], c["min_peak"], c["excludes"])

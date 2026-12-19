"""Independent rational and interval checks of the calorimetric case. No solver."""

from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import json
import csv
from mpmath import iv

iv.dps = 53
I = iv.mpf
OUT = Path(__file__).resolve().parent.parent / "results" / "forecast"


def D(y):
    return F(str(y))


def J(x):
    x = F(x)
    return I(x.numerator) / x.denominator


# x is LiCl fraction. s=0 KCl terminal, s=1 LiCl.
R = D("8.314462618")
xK = "10 20 29 34.9 39.9 41.4 42 45 45.1 50 60 70 80 89.91".split()
temp = "568 512 452 416 371 357 357 390 392 454 553 631 688 736".split()
points = {
    "B" + str(i + 1): (1 - D(x) / 100, D(t) + D("273.15"))
    for i, (x, t) in enumerate(zip(xK, temp))
}
coeff = [
    list(map(D, "4755 215.399 .012734 -33.581 182000".split())),
    list(map(D, "4420 197.318 .016435 -31.966 0".split())),
]


def fusion(s, t):
    a, b, c, e, f = map(J, coeff[s])
    return a + t * (b + c * t + e * iv.log(t)) + f / t


def heat(s, x):
    # H=(a+b x)x(1-x) in J/mol.
    a = -17570
    b = -377
    return (1 - x) ** 2 * (a + 2 * b * x) if s else x * x * (a - b + 2 * b * x)


@lru_cache(None)
def drive(s, x, T):
    t = J(T)
    return iv.log(J(x if s else 1 - x)) + (fusion(s, t) + J(heat(s, x))) / (J(R) * t)


def scale(x, s):
    return -((x - s) ** 2) / 2


def kernel(t, x, s):
    return scale(max(x, t), 1) if s else min(F(), (t * t - x * x) / 2)


def area(a, b, left, mid, right, it=0):
    # Integral of the absolute value of a quadratic on [a,b]. The sign
    # of all its Bernstein coefficients suffices for exact integration.
    v = 2 * mid - (left + right) / 2
    if min(v, left, right) >= 0 or max(v, left, right) <= 0 or it >= 23:
        return (abs(left) + abs(v) + abs(right)) * (b - a) / 3
    h = (a + b) / 2
    return area(a, h, left, (2 * left + v + mid) / 4, mid, it + 1) + area(
        h, b, mid, (mid + v + 2 * right) / 4, right, it + 1
    )


def norm(data):
    # data entries are signed multipliers and rational feed positions.
    z = sum(m * scale(x, s) for m, x, s in data)
    assert z == 0
    pieces = sorted({F(0), F(1)} | {x for m, x, s in data})

    def raw(t):
        return sum(m * kernel(t, x, s) for m, x, s in data)

    return sum(
        area(a, b, raw(a), raw((a + b) / 2), raw(b)) for a, b in zip(pieces, pieces[1:])
    )


def check(name, y):
    n = int(name) if name.isdigit() else 8
    q = []
    order = sorted(points, key=points.get)
    for i, s, sg, m in y["multipliers"]:
        assert sg in (-1, 1) and s in (0, 1) and D(m) > 0
        if sg < 0:
            assert s == int(order.index(i) >= n)
        x, t = points[i]
        q.append((sg * D(m), x, s, t + 2 * sg))
    test = y["target"]
    if test:
        x, s, sg, T = test
        assert s in (0, 1) and sg in (-1, 1)
        q.append((F(-sg), D(x), s, D(T)))
    # Eliminate k(0) exactly by using the largest nonzero input constant.
    j = max(
        range(len(q) - int(bool(test))),
        key=lambda i: abs(q[i][0] * scale(q[i][1], q[i][2])),
    )
    gap = sum(m * scale(x, s) for m, x, s, t in q)
    m, x, s, t = q[j]
    mnew = m - gap / scale(x, s)
    assert mnew * m > 0
    q[j] = (mnew, x, s, t)
    N = norm([(m, x, s) for m, x, s, t in q])
    d = sum(J(m) * drive(s, x, t) for m, x, s, t in q)
    if not test:
        L = d / J(N)
        cap = {7: 78, 8: D("15.7528"), 9: 203}[n]
        assert L > J(cap), (name, L)
        return dict(name=name, kind="L lower", bound=str(L), check=float(cap))
    # q includes -sg times the target, so d-L*N>0 proves sg*D_target<0.
    gap = d - J(N) * 24
    assert gap > 0, (name, gap)
    return dict(name=name, kind="positive drive margin", bound=str(gap), check=0)


def piecewise(tab, limit=D("15.753"), floor=-4):
    pts = list(map(D, tab["knots"]))
    v = list(map(D, tab["slopes"]))
    k = D(tab["start"])
    assert pts[0] == 0 and pts[-1] == 1 and len(pts) == len(v) + 1
    lower = k
    cells = []
    for a, b, w in zip(pts, pts[1:], v):
        assert b > a
        cells.append((a, b, k, w))
        k += w * (b - a)
        lower = min(k, lower)
    assert max(map(abs, v)) < limit
    assert lower > floor

    @lru_cache(None)
    def evaluate(s, x):
        def seg(a, b, k, w):
            h = b - a
            return (s - a) * (k * h + w * h * h / 2) - (k * h * h / 2 + w * h**3 / 3)

        # A_s(x)= integral from s to x of (s-u) k(u) du.
        return sum(seg(a, min(x, b), k, w) for a, b, k, w in cells if a < x) - s * sum(
            seg(a, b, k, w) for a, b, k, w in cells
        )

    return evaluate


def verify_solution(data):
    y = piecewise(data["solution"])
    marks = []
    for i, (x, t) in points.items():
        winning = int(x > D(".58"))
        for s in [0, 1]:
            hi = -drive(s, x, t + 2) - J(y(s, x))
            assert hi > 0
            marks.append(hi)
        lo = drive(winning, x, t - 2) + J(y(winning, x))
        assert lo > 0
        marks.append(lo)
    return dict(
        name="upper",
        kind="minimum positive drive margin",
        bound=str(min(marks)),
        check=0,
    )


def run():
    d = json.loads((OUT / "basinproof.json").read_text(), parse_float=F)
    assert set(d) == {"solution", "7", "8", "9"} | {
        name + str(s) for name in ["cold", "hot", "left", "right"] for s in [0, 1]
    }
    rows = [check(k, v) for k, v in d.items() if k != "solution"]
    rows.append(verify_solution(d))
    # Independently check signs and common temperatures used in the crossover proof.
    for name, (x, T, l, h) in {
        "cold": (".58209", "625.39", -1, -1),
        "hot": (".58146", "628.24", 1, 1),
        "left": (".58054", "627.43", -1, 1),
        "right": (".58308", "626.36", 1, -1),
    }.items():
        for s, sg in enumerate((l, h)):
            assert d[name + str(s)]["target"] == [D(x), s, sg, D(T)]
    for i in rows:
        print(i["name"], i["bound"][:30])
    with (OUT / "basin_checked.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    run()

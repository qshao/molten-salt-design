"""Bounds on mixing heat from a reference-independent contrast and pure endpoint zeros."""

from dropcontrast import X, D, F, value, T
from certify_joint import fusionH, OUT, csv
from certify_basin import area
from functools import lru_cache


def cdf(u, p):
    a, b, c = p
    if u <= a:
        return F(0)
    if u >= c:
        return F(1)
    if u <= b:
        return (u - a) ** 2 / (b - a) / (c - a)
    return 1 - (u - c) ** 2 / (c - b) / (c - a)


@lru_cache(None)
def dist(y, centers=tuple(X)):
    p = [F(0), y, F(1)]
    cells = sorted(set([*centers, *p]))

    def f(u):
        return cdf(u, p) - cdf(u, centers)

    return sum(area(a, b, f(a), f((a + b) / 2), f(b)) for a, b in zip(cells, cells[1:]))


def threshold(lo, hi, t, dx, add, limit, m=100):
    # Rational for all steps. Limit in J/mol, add in positive contrast units.
    W = value(dx, -1) - add
    assert W < 0
    hk, hl = [fusionH(i, t) for i in [0, 1]]
    assert hk > hl
    d = (hi - lo) / m
    lower = []
    for i in range(m):
        a = lo + d * i
        b = a + d
        y = (a + b) / 2
        w = dist(y) + d / 6 + dx
        q = max(a, min(b, F(1, 2)))
        v = q * (1 - q)
        h0 = hk + b * (hl - hk) + W * v
        k = 2 * (h0 - limit) / (v * w)
        lower.append([k, h0, *[h0 - K * v * w / 2 for K in [100000, 200000, 300000]]])
    k, *L = [min(v) for v in zip(*lower)]
    return dict(
        a=float(lo),
        b=float(hi),
        T=float(t),
        dx=float(dx),
        margin=add,
        target=float(limit),
        W=float(W),
        Kmin=float(k),
        f0=float(L[0]),
        f100=float(L[1]),
        f200=float(L[2]),
        f300=float(L[3]),
        Cp100=float((L[1] - limit) / (T[1] - t)),
        Cp200=float((L[2] - limit) / (T[1] - t)),
    )


def run():
    rows = []
    target = D("3.13") * 4184 * D("1.01")
    for a, b, t, m in [
        ("0", "1", 620, 300),
        (".55", ".61", 620, 60),
        (".58", ".595", 623, 15),
        (".585", ".585", "628.15", 1),
    ]:
        for dx in [0, 0.0005, 0.001, 0.002, 0.005]:
            for add in [0, 100, 1000]:
                row = threshold(D(a), D(b), D(t), D(dx), add, target, m)
                rows.append(row)
    for row in rows:
        if row["margin"] == 0 and row["dx"] in [0, 0.001, 0.005]:
            print(
                *(
                    round(row[j], 4)
                    for j in ["a", "b", "dx", "Kmin", "f0", "f100", "f200", "Cp100"]
                )
            )
    with (OUT / "triangles.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("W1(.582)", float(dist(D(".582"))))


if __name__ == "__main__":
    run()

"""Sharp independent assay thresholds for the drop contrast, including moving molar mass."""

from certify_basin import D, J, F, I, OUT, csv
from heats import X, T
from itertools import product

V = list(map(D, ["1059.07", "1216.56", "1324.74"]))
E = list(map(D, ["1.90", "2.71", ".92"]))
A = list(map(D, ["297.62", "297.73", "297.48"]))


def lines(sign):
    c = []
    d = []
    for j in range(3):
        heat = V[j] + E[j] * sign * (-1 if j != 1 else 1)
        k = (
            D("74.551") * heat
            + (A[j] - D("298.15")) * D("51.287")
            + (T[1] - T[j]) * D("73.597")
        )
        l = (
            D("42.394") * heat
            + (A[j] - D("298.15")) * D("48.028")
            + (T[1] - T[j]) * D("63.245")
        )
        c.append(k)
        d.append(l - k)
    return c, d


def check(eps, sg, centers=X):
    c, d = lines(sg)
    x = [I([J(v - eps).a, J(v + eps).b]) for v in centers]
    y = [J(v) + J(w) * u for v, w, u in zip(c, d, x)]
    p = (y[1] - y[0]) / (x[1] - x[0])
    q = (y[2] - y[1]) / (x[2] - x[1])
    dd = (q - p) / (x[2] - x[0])
    for a, b in zip(x, d):
        deriv = p + dd * (2 * a - x[0] - x[1])
        assert J(b) < deriv, (eps, sg, b, deriv)


def value(eps, sg, centers=X):
    c, d = lines(sg)
    x = [v + sg * eps * (1 if j != 1 else -1) for j, v in enumerate(centers)]
    a, b, y = x
    w = (b - a) / (y - a)
    v = [u + p * q for u, p, q in zip(c, d, x)]
    return (v[1] - (1 - w) * v[0] - w * v[2]) / ((b - a) * (y - b))


def run():
    out = []
    for first in (X[0], F(251, 1000), F(1, 4)):
        centers = [first, *X[1:]]
        for s in (-1, 1):
            check(D(".005"), s, centers)
        for e in map(D, [0, 0.0005, 0.001, 0.002, 0.003, 0.004, 0.0048, 0.0049, 0.005]):
            out.append(
                dict(
                    first=float(first),
                    eps=float(e),
                    lo=float(value(e, -1, centers)),
                    hi=float(value(e, 1, centers)),
                )
            )
    print(out[0], out[9], out[18])
    for t, sg in [(-15200, -1), (0, 1)]:
        a, b = F(0), F(5, 1000)
        for _ in range(28):
            m = (a + b) / 2
            if sg * (value(m, sg) - t) < 0:
                a = m
            else:
                b = m
        assert sg * (value(a, sg) - t) < 0 < sg * (value(b, sg) - t)
        print(t, float(a), float(b))
    with (OUT / "drop_assay.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    run()

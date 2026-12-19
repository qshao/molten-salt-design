"""Check the certificate using the diagram axes, mpmath interval arithmetic, no conic solver."""

import json
import csv
from pathlib import Path
from itertools import combinations
from fractions import Fraction as F
from mpmath import iv

iv.dps = 48
I = iv.mpf
log = iv.log
exp = iv.exp
OUT = Path(__file__).resolve().parents[1] / "results" / "solids"


def mp(x):
    return I(x.numerator) / x.denominator


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def norm(x):
    assert min(x) >= 0 and sum(x) > 0
    return [u / sum(x) for u in x]


def data():
    # nominal axes and the ratios given in the project ledger
    def marker(a, p, q):
        t = F(1300) - (q - (71 if a else 66)) * 500 / (408 if a else 415)
        x = (p - F("152.5" if a else "764.5")) / F("460.5" if a else "478.5")
        r = F(".382" if a else ".6525")
        return [x, (1 - x) * r / (1 + r), (1 - x) / (1 + r)], t

    v = [
        ([F(".24"), F(".21"), F(".55")], F("851.2")),
        marker(True, F("236.5"), F("418")),
        marker(False, F("883.5"), F("419.5")),
        marker(True, F("246"), F("398.5")),
    ]
    X, T = zip(*v)
    B = T[-1] - 10
    assert min(B - u - 10 for u in T[:-1]) > 0
    scale = [F(".008314462618") / (1 / (u + 10) - 1 / B) for u in T[:-1]]
    return X, scale


def divide(V):
    i, j = max(
        combinations(range(3), 2),
        key=lambda z: sum((a - b) ** 2 for a, b in zip(V[z[0]], V[z[1]])),
    )
    for h in (i, j):
        v = V.copy()
        v[h] = [(a + b) / 2 for a, b in zip(V[i], V[j])]
        yield v


def fixed(X, q, D, w, m):
    # q_i=multiplier times scaled heat factor. Calculate net imbalances exactly.
    net = [[a * u for u in w] for a in q]
    total = I(0)
    for i, j, f in D:
        assert i != j and i in range(4) and j in range(4) and len(f) == 3
        assert min(f) >= 0
        t = sum(f)
        for k, h in enumerate(f):
            if not h:
                continue
            total += mp(h) * log(mp(h / (t * X[i][k])))
            if i < 3:
                net[i][k] -= h
            if j < 3:
                net[j][k] += h
    # Route each remainder on a single-coordinate edge i to hot or hot to i.
    for i, v in enumerate(net):
        for k, h in enumerate(v):
            if h:
                total -= mp(abs(h)) * log(mp(X[i if h > 0 else 3][k]))
    affine = sum(
        mp(q[i] * a) * log(mp(X[-1][k] / X[i][k]))
        for i in range(3)
        for k, a in enumerate(w)
    )
    return mp(m) * affine + mp(1 - m) * total


def check(item):
    X, s = data()
    m = item["m"]
    threshold = item["H"]
    assert item["ids"] == [15, 749, 752] and 0 <= m < 1
    values = []

    def verify(V, d):
        if type(d) == list:
            assert len(d) == 2
            for v, part in zip(divide(V), d):
                verify(v, part)
            return
        assert d["vertices"] == V and len(d["dual"]) == 3 and len(d["t"]) == 3
        t = norm(d["t"])
        q = [a * b for a, b in zip(s, t)]
        for w, D in zip(V, d["dual"]):
            values.append(fixed(X, q, D, w, m))

    verify([[F(i == j) for j in range(3)] for i in range(3)], item["tree"])
    vmax = max(v.b for v in values)
    assert vmax < mp(threshold), (vmax, threshold)
    pair = item["pair"]
    w = norm(pair["w"])
    assert len(w) == len(pair["delta"]) == 3
    gains = []
    for i, z in enumerate(pair["delta"]):
        assert len(z) == 3
        assert dot([mp(v) for v in X[i]], [exp(mp(v)) for v in z]) < 1
        assert dot([mp(v) for v in X[3]], [exp(-mp(v)) for v in z]) < 1
        for k in range(3):
            # At M=1 and m/M<1, each two-contact example can retain pure endpoints.
            hot = log(mp(X[3][k])) / 2
            assert log(mp(X[3][k])) < hot < 0
            assert log(mp(X[i][k])) < hot - mp(z[k]) < 0
        gains.append(
            sum(
                mp(s[i] * w[k])
                * (mp(m) * log(mp(X[3][k] / X[i][k])) + mp(1 - m) * mp(z[k]))
                for k in range(3)
            )
        )
    vmin = min(v.a for v in gains)
    assert vmin > mp(threshold), (vmin, threshold)
    # Conservative display rounding. Reverify rounded decimals in interval arithmetic.
    v1 = round(float(vmax) + 0.000001, 6)
    v2 = round(float(vmin) - 0.000001, 6)
    assert vmax < I(str(v1)) and vmin > I(str(v2))
    return dict(
        m=float(m),
        threshold=float(threshold),
        upper=v1,
        pair_witness=v2,
        cells=len(values) // 3,
    )


if __name__ == "__main__":
    data0 = json.loads((OUT / "flow.json").read_text(), parse_float=F)
    rows = [check(z) for z in data0]
    print(rows)
    with (OUT / "flow_check.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

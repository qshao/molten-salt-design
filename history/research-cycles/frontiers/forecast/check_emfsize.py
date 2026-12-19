"""Independent high-precision replay for the molecular EMF implications."""

from certify_basin import F, D, J, iv, I, OUT, R, fusion, json, csv
from itertools import permutations
from math import prod
from functools import lru_cache

iv.dps = 53


def setup(row):
    T = J(D("913.15"))
    A = J(D("841.15") + row["dt"])
    z = J(D(".05") - row["dx"])
    w = J(D(".1") + row["dx"])
    d = J((D("1.74") + row["offset"]) * D("96.485") / row["factor"] / R) / T
    delta = fusion(1, A) / (J(R) * A) - J(row["heat"] / R) * (1 / A - 1 / T) - d
    assert z > 0 and w > z and d > 0 and delta > 0
    return z, w, d, delta


def states(n, equal):
    return [(m, k) for m in range(n if equal else 1, n + 1) for k in range(m + 1)]


def exclusion(proofs, n, equal, q):
    z, w, d, b = q
    L = b / w
    H = b / z
    start = F(0)
    worst = 10.0
    for path, v in sorted(proofs):
        assert len(v) == 4 and min(v[2:]) >= 0
        a, c, g, h = map(J, v)
        N = 2 ** len(path)
        i = int("0" + path, 2)
        assert start == F(i, N)
        start = F(i + 1, N)
        for s in [i, i + 1]:
            u = L + (H - L) * s / N
            for m, k in states(n, equal):
                f = iv.exp(k * u - m * b)
                y = (
                    a * ((iv.exp(d * m) if k == 0 else 0) - 1)
                    + c * (1 - f)
                    + g * (m * z - k)
                    + h * f * (k - w * m)
                )
                assert y > 0, (n, path, v, m, k, y)
                worst = min(worst, float((y / (1 + f)).a))
    assert start == 1
    return worst


def det(a):
    b = list(range(len(a)))
    return sum(
        (-1) ** sum(p[i] > p[j] for i in b for j in b if i < j)
        * prod(a[i][j] for i, j in enumerate(p))
        for p in permutations(b)
    )


def positive(q, v):
    z, w, d, b = q
    n = v["size"]
    u = J(v["u"])
    assert b / w < u < b / z
    M = []
    for m, k in states(n, v["eq"]):
        f = iv.exp(k * u - m * b)
        a = 1 / (1 + f)
        M.append(
            [
                a * ((iv.exp(m * d) if k == 0 else 0) - 1),
                a * (1 - f),
                a * (z * m - k),
                a * f * (k - w * m),
            ]
        )
    base = v["basis"]
    assert len(set(base)) == 4
    A = [M[i] for i in base]
    r = [-sum(row[i] for row in M) for i in range(4)]
    den = det(A)
    assert abs(den) > I("1e-30")
    weights = [I(1)] * len(M)
    for j, i in enumerate(base):
        a = A.copy()
        a[j] = r
        y = det(a) / den
        assert y > 0
        weights[i] += y
    for j in range(4):
        assert abs(sum(w * row[j] for w, row in zip(weights, M))) < I("1e-23")
    return float((1 / sum(weights)).a)


def run():
    data = json.loads((OUT / "emfsize.json").read_text(), parse_float=F)
    checks = []
    for j, row in enumerate(data):
        q = setup(row)
        a = {key: float(row[key]) for key in ["factor", "offset", "dx", "heat", "dt"]}
        for name in ["mixed", "equal"]:
            eq = name == "equal"
            r = row[name]
            n = r["excluded"]
            lower = row["mixed"]["excluded"] + 1 if eq else n
            assert set(r["proofs"]) == {str(u) for u in range(lower, n + 1)}
            P = [
                exclusion(rows, int(size), eq, q) for size, rows in r["proofs"].items()
            ]
            assert r["witness"]["size"] == n + 1 and r["witness"]["eq"] == eq
            slack = positive(q, r["witness"])
            a[name] = n + 1
            a[name + "_gap"] = min(P) if P else a["mixed_gap"]
            a[name + "_open"] = slack
        checks.append(a)
        print(j, a["mixed"], a["equal"])
    with (OUT / "emfsize_checked.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(checks[0]))
        w.writeheader()
        w.writerows(checks)


if __name__ == "__main__":
    run()

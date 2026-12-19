"""Independent replay of the saved exclusion witnesses without linear programming.

Use integer powers, exact rational sums, finite differences of the scalar
liquid energy, and an independent translation of the few solid energies used.
"""

from fractions import Fraction
from itertools import combinations
from collections import defaultdict
import numpy as np
from ladder35 import R, read, save
from audit36 import ALL, DATA
from rubidium36 import mixed, fusion
from compatible36 import potential
from solids36 import raw, trans, solutions, compound, HENRY


def vector(value):
    return tuple(Fraction(v) for v in value.split("|"))


def terms(x, v, k):
    # coefficients of (x+s v)^k through s^2, by direct multiplication
    result = [Fraction(1), Fraction(0), Fraction(0)]
    for a, b, n in zip(x, v, k):
        for _ in range(n):
            e, g, h = result
            result = [a * e, a * g + b * e, a * h + b * g]
    return result


def value(s, a, t, x, m):
    law = ALL[m]
    ref = mixed(s, a, x, t, "SP" if m == "SP" else "S", full=True)[1]
    if m != "SP":
        ref += potential(law, s, a, x)[1]
    return ref + R * t * x @ np.log(x)


def solid(name, s, a, t, v):
    pure = -np.array([raw(c, a, t)[0] if c != "R" else fusion(a, t) for c in s])
    if len(name) == 1:
        assert v[s.index(name)] == 1.0
        return pure @ v - (max(0.0, trans(t)) if name == "C" and a == "Cl" else 0.0)
    if name == "LR":
        assert v[s.index("L")] == v[s.index("R")] == 0.5
        return -18811 + 14.093 * t
    if name == "LC":
        return compound(a, t, "mixed")[1]
    assert name.endswith("_sol")
    lab = name.split("_")[0]
    r = v[v > 0]
    assert len(r) == 2 and abs(v[s.index(lab[0])] + v[s.index(lab[1])] - 1) < 1e-12
    y = v[s.index(lab[0])]
    g = v @ pure + R * t * (r @ np.log(r))
    if lab == "KR":
        assert a == "F"
        return g + 2500 * y * (1 - y)
    if a == "F":
        k, h, cap = HENRY[lab]
        assert v[s.index(k)] <= cap
        return g + h * v[s.index(k)]
    k, A, B = solutions(lab, t)
    y = v[s.index(k)]
    return g + y * (1 - y) * (A + B * y)


def verify(group):
    item = group[0]
    s, a, t, m = item["s"], item["a"], float(item["T"]), item["law"]
    obs = DATA[int(item["id"])]
    assert (obs.s, obs.a) == (s, a) and abs(t - obs.t - float(item["extra"])) < 1e-9
    degree = int(item["degree"])
    checks = defaultdict(Fraction)
    total = 0.0
    error = 0.0
    weight = Fraction(0)
    for r in group:
        w = Fraction(r["weight"])
        X = vector(r["x"])
        V = vector(r["v"])
        curv = r["type"] == "curv"
        assert min(X) > 0 and sum(X) == 1 and w > 0 and sum(V) == 1 - int(curv)
        for d in range(3, degree + 1):
            for i, j in combinations(range(1, d), 2):
                k = (i, j - i, d - j)
                z = terms(X, V, k)
                checks[k] += w * (-2 * z[2] if curv else z[1] - (d - 1) * z[0])
        x, v = np.array(X, float), np.array(V, float)
        if curv:
            step = 1e-4
            g = [value(s, a, t, x + i * step * v, m) for i in range(-2, 3)]
            est = (g[0] - 16 * g[1] + 30 * g[2] - 16 * g[3] + g[4]) / (12 * step**2)
            est += float(r["alpha"]) * R * t * (v * v / x).sum()
        else:
            assert min(V) >= 0 and np.allclose(x, obs.x)
            h = 1.0e-5
            g = [value(s, a, t, x + i * h * (v - x), m) for i in (-1, 0, 1)]
            est = g[1] + (g[2] - g[0]) / (2 * h) - solid(r["type"], s, a, t, v)
            weight += w
        total += est * float(w)
        error += abs(est - float(r["drive"])) * float(w)
    assert not any(checks.values()) and weight == 1 and total > 0 and error < 0.01
    return len(checks), total, error


def main():
    fields = "law id extra alpha degree"

    def key(row):
        return tuple(row[k] for k in fields.split())

    groups = defaultdict(list)
    for row in read("dual_terms"):
        groups[key(row)].append(row)
    matched = {
        key(q): float(q["surplus"]) for q in read("dual") if q["status"] == "excluded"
    }
    assert groups.keys() == matched.keys()
    out = []
    for k, g in groups.items():
        n, d, e = verify(g)
        assert abs(d - matched[k]) < 0.01
        out.append([*k, n, matched[k], d, e])
    save("dual_replay", fields + " moments gap replay error", out)
    print(len(out), "matched witnesses")


if __name__ == "__main__":
    main()

"""Activity contrast with corrections from independently measured binary paths."""

import numpy as np
from context42 import OUT, R, save
from direction42 import DIRECTION  # noqa:F401
from lattice42 import MODELS
from itertools import combinations
from activity42 import six
from surfaces import term


def projected(law, x, t):
    # Holds for any differentiable g(u) on each open edge. The result is
    # one scalar M for the symmetric Muggianu reference, in RT units.
    u = np.array([1.0, 0.0, -1.0])
    s = "LNK"
    a = 0.0
    logs = []
    for i, j in combinations(range(3), 2):
        v = 0.5 * (1 + x[i] - x[j])
        p = np.array([v, 1 - v])
        pair = s[i] + s[j]
        z = law.state(pair, "Cl", p, t)
        w = (x[i] * x[j]) / p.prod()
        d = 0.5 * (u[i] - u[j])
        dw = (x[i] * u[j] + x[j] * u[i] - w * d * (1 - 2 * v)) / p.prod()
        mu = z.mu(p) / (R * t)
        b = dw * p + w * d * np.array([1.0, -1.0])
        a += b @ mu
        for k in [0, 1]:
            logs.append((pair, p[0], k, b[k], mu[k]))
    return a, logs


def cubic(law, s, t):
    v = 0
    for w, r in zip([-1, 3, -3, 1], [0.05, 0.35, 0.65, 0.95]):
        p = np.array([r, 1 - r])
        m = law.state(s, "Cl", p, t).mu(p)
        v += w * (m[0] - m[-1])
    return -v / (96 * 0.3**3)


def run(name, t):
    law = MODELS[name]
    n = 0.30
    h = 0.30
    a = six(name, t, n, h, False)
    total = sum(q["weight"] * q["excess"] for q in a)
    b, c = [cubic(law, s, t) for s in ["LN", "NK"]]
    k = 6 * n * h * h / (R * t)
    corr = total - k * (b - c)
    records = []
    proj = 0.0
    for i in a[:3]:
        x = np.fromstring(i["x"], sep="/")
        r, z = projected(law, x, t)
        w = i["weight"]
        proj += w * (i["excess"] - r)
        for pair, p, u, d, m in z:
            records.append(
                dict(
                    name=name,
                    T=t,
                    system=pair,
                    xi=p,
                    component=pair[u],
                    weight=-w * d,
                    excess=m,
                    applies_to=i["x"],
                )
            )
    if name in ["SP", "Pair"]:
        assert abs(proj) < 1e-10
    assert abs(proj - sum(q["weight"] * q["excess"] for q in records + a[:3])) < 1.0e-10
    return dict(
        name=name,
        T=t,
        C=total,
        bLN=b,
        bNK=c,
        L2corrected=corr,
        projected=proj,
        single_max=sum(abs(q["weight"]) for q in records) + 4,
        quad=np.linalg.norm([q["weight"] for q in records + a[:3]]),
    ), records


def check():
    # Against arbitrary binary polynomials in the site difference, test
    # cancellation through the quadratic Redlich-Kister coefficient.
    n = h = 0.30
    for i, j in combinations(range(3), 2):
        for k in range(3):
            C = 0.0
            for q in six("38", 1100, n, h, False):
                x = np.fromstring(q["x"], sep="/")
                if len(x) == 2:
                    x = np.array([x[0], 0.0, x[1]])
                y = x[i] - x[j]
                d = term(x, i, j, [y**k, 2 * k * y ** max(k - 1, 0), 0.0]).v
                C += q["weight"] * (d[0] - d[-1])
            target = (
                6 * n * h * h * (1 if i == 0 else -1) if k == 2 and 1 in (i, j) else 0.0
            )
            assert abs(C - target) < 1.0e-10


def main():
    check()
    table = []
    allrows = []
    for name in [
        "38",
        "Pair",
        "SP",
        "full0",
        "full1",
        "thermal1",
        "freeze1",
        "linearS",
        "none",
        "smallS",
        "smallH",
        "largeS",
    ]:
        for t in [1100.0, 1200.0]:
            row, logs = run(name, t)
            table.append(row)
            allrows += logs
            if t == 1100:
                print(
                    name,
                    *(
                        round(row[k], 5)
                        for k in ["C", "L2corrected", "projected", "single_max", "quad"]
                    ),
                )
    save(OUT / "controls.csv", table)
    save(OUT / "controls_inputs.csv", allrows)


if __name__ == "__main__":
    main()

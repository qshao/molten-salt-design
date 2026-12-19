"""Fixed calorimetric experiments to distinguish the local Gibbs hypotheses.
All input streams use an isothermal liquid reference state. No parameters fitted.
"""

import numpy as np
from scipy.optimize import brentq
from context42 import OUT, fmt, save
from direction42 import DIRECTION  # noqa:F401
from lattice42 import MODELS
from itertools import combinations


def layouts():
    def d(n):
        return (np.sqrt(1 + 3 * (1 - n) ** 2) - 1) / 3

    n = brentq(lambda n: (1 - n) * (1 - 3 * n) - d(n) ** 2, 0, 1 / 3)
    a = (1 - n + d(n)) / 2
    yield "max", np.array([a, n, 1 - n - a])
    yield "round", np.array([0.42, 0.32, 0.26])
    yield "equimolar", np.full(3, 1 / 3)
    p = (3 + np.sqrt(3)) / 8
    yield "left", np.array([p, 0.25, 0.75 - p])
    yield "right", np.array([0.75 - p, 0.25, p])
    yield "left60", np.array([0.6, 0.25, 0.15])
    yield "right60", np.array([0.15, 0.25, 0.6])
    for n in [0.09, 0.126, 0.15, 0.19]:
        yield "D" + str(n), np.array([0.592 * (1 - n), n, 0.408 * (1 - n)])


def trial(name, feed, x, t):
    law = MODELS[name]
    a = law.state("LNK", "Cl", x, t)
    # Combine a mole fraction 1-n of a molten LK host with n pure molten NaCl
    n = x[1]
    p = x[[0, 2]] / (1 - n)
    b = law.state("LK", "Cl", p, t)
    # Also mix LN and NK liquids with the same Na fraction. This requires
    # no pure reference and can be implemented with the same two stocks.
    c = law.state("LN", "Cl", np.array([1 - n, n]), t)
    d = law.state("NK", "Cl", np.array([n, 1 - n]), t)
    q = c.enthalpy * p[0] + d.enthalpy * p[1]
    # Binary extension from three independent binary mixing measurements.
    base = 0.0
    for i, j in combinations(range(3), 2):
        u = (1 + x[i] - x[j]) / 2
        h = law.state("LNK"[i] + "LNK"[j], "Cl", np.array([u, 1 - u]), t).enthalpy
        base += x[i] * x[j] * h / (u * (1 - u))
    return dict(
        name=name,
        feed=feed,
        T=t,
        x=fmt(x),
        mu=fmt(a.mu(x)),
        g=a.g,
        H=a.enthalpy,
        Cp=a.cp,
        residual=a.enthalpy - base,
        pLi=p[0],
        addNa=a.enthalpy - (1 - n) * b.enthalpy,
        stocks=a.enthalpy - q,
        byNa=(a.enthalpy - (1 - n) * b.enthalpy) / n,
    )


def main():
    runs = []
    pairs = []
    for name in [
        "38",
        "SP",
        "full0",
        "full1",
        "freeze1",
        "thermal1",
        "none",
        "linearH",
        "linearS",
        "closedH",
        "closedS",
        "smallH",
        "smallS",
        "largeH",
        "largeS",
    ]:
        for t in [1100, 1120, 1200]:
            p = {tag: trial(name, tag, x, t) for tag, x in layouts()}
            runs.extend(p.values())
            for i, j in [("left", "right"), ("left60", "right60")]:
                pairs.append(
                    dict(
                        name=name,
                        T=t,
                        feed=i,
                        **{
                            k: p[i][k] - p[j][k]
                            for k in ["H", "g", "Cp", "residual", "stocks", "addNa"]
                        },
                    )
                )
    for feed, x in layouts():
        z = [r for r in runs if r["feed"] == feed and r["T"] == 1120]
        a, b = [next(r for r in z if r["name"] == n) for n in ["smallH", "smallS"]]
        h = -8700 * x.prod() * (1 + x[0] - x[2])
        for k in ["H", "residual", "stocks", "addNa"]:
            assert abs(a[k] - b[k] - h) < 1.0e-8
        assert abs(a["Cp"] - b["Cp"]) < 1.0e-10
        print(feed, fmt(x), round(h, 2), round(a["stocks"], 2), round(b["stocks"], 2))
    save(OUT / "calorimetry.csv", runs)
    save(OUT / "asymmetry.csv", pairs)


if __name__ == "__main__":
    main()

"""Two paths to test third-body directionality using six activity ratios."""

from itertools import product
from context42 import OUT, save, R, fmt
from lattice42 import MODELS
from direction42 import DIRECTION  # noqa:F401
import numpy as np


def six(name, t, n, h, relative):
    a = MODELS[name]
    rows = []
    for z, scale in [(n, 1.0), (0.0, -1.0)]:
        w = h * (1 - z) if relative else h
        for i, c in zip([-1, 0, 1], [1.0, -2.0, 1.0]):
            x = np.array([0.5 * (1 - z) + i * w, z, 0.5 * (1 - z) - i * w])
            s = "LNK" if z else "LK"
            if z == 0:
                x = x[[0, 2]]
            v = a.state(s, "Cl", x, t)
            r = (v.mu(x)[0] - v.mu(x)[-1]) / (R * t)
            m = np.eye(len(x))[0] - np.eye(len(x))[-1]
            u = m @ v.h / (R * t)
            rows.append(
                dict(
                    name=name,
                    t=t,
                    n=n,
                    h=h,
                    relative=relative,
                    s=s,
                    x=fmt(x),
                    excess=r,
                    activity=r + np.log(x[0] / x[-1]),
                    weight=c * scale / (1 - z) ** 2 if relative else c * scale,
                    dx=np.ptp(u),
                    raw_dx=np.ptp(u + m / x),
                )
            )
    return rows


def main():
    logs = []
    data = []
    for t, relative in product([1100.0, 1200.0], [False, True]):
        n = 0.3
        h = 0.4 if relative else 0.3
        y = {}
        for name in [
            "38",
            "SP",
            "Pair",
            "none",
            "full0",
            "full1",
            "odd1",
            "freeze1",
            "thermal1",
            "linearH",
            "linearS",
            "freeH",
            "closedH",
            "smallS",
            "smallH",
            "largeS",
            "largeH",
        ]:
            tab = six(name, t, n, h, relative)
            data += tab
            z = np.array([r["weight"] for r in tab])
            b = sum(abs(z))
            r = np.linalg.norm(z)
            C = sum(q["excess"] * q["weight"] for q in tab)
            y[name] = C
            logs.append(
                dict(
                    name=name,
                    t=t,
                    n=n,
                    h=h,
                    relative=relative,
                    C=C,
                    ratio=np.exp(C),
                    vs38=C - y["38"],
                    worst=b,
                    independent=r,
                    dx=sum(q["dx"] * abs(q["weight"]) for q in tab),
                    raw_dx=sum(q["raw_dx"] * abs(q["weight"]) for q in tab),
                )
            )
            if not relative and t == 1100:
                print(
                    name,
                    round(C, 6),
                    round(logs[-1]["dx"], 1),
                    round(logs[-1]["raw_dx"], 1),
                )
        for k in ["linearH", "linearS", "closedH", "freeH"]:
            assert abs(y[k] - y["none"]) < 1e-9
        for k in ["small", "large"]:
            for v, T in [("H", t), ("S", 627.15)]:
                assert (
                    abs(
                        y[k + v]
                        - y["none"]
                        - 104400 * n * h * h / (R * T) * (1 if k == "small" else -1)
                    )
                    < 1e-8
                )
    save(OUT / "contrast.csv", logs)
    save(OUT / "ratios.csv", data)


if __name__ == "__main__":
    main()

"""A fixed-composition upper-endpoint test complementing latent heat.
Stress only. Corners are sampled, without certifying interior extrema.
"""

import numpy as np
from itertools import permutations
from context42 import OUT, save, fmt
from branch42 import temperature
from lattice42 import last
import multiprocessing as mp


def job(p):
    n, name, W = p
    x = np.array([0.592 * (1 - n), n, 0.408 * (1 - n)])
    out = []
    for e in [0, 0.001, 0.002, 0.005]:
        for direction in list(permutations([0, 1, -1])) if e else [(0, 0, 0)]:
            z = x + e * np.array(direction)
            t, y = last(name, "LNK", z, W)
            out.append(dict(n=n, name=name, W=W, x=fmt(z), e=e, top=t, y=fmt(y)))
    return out


def main():
    names = ["38", "smallS", "smallH", "full1"]
    jobs = [
        (n, v, W)
        for n in [0.085, 0.087, 0.09, 0.10, 0.11, 0.115, 0.12, 0.126, 0.15, 0.19]
        for v in names
        for W in [100000, 24700]
    ]
    with mp.Pool(4) as p:
        rows = [r for group in p.map(job, jobs) for r in group]
    save(OUT / "design_vertices.csv", rows)
    out = []
    observations = []
    for n in sorted(set(q["n"] for q in rows)):
        for e in [0, 0.001, 0.002, 0.005]:
            r = [q for q in rows if q["n"] == n and q["e"] <= e]
            a = [q["top"] for q in r if q["name"] == "38"]
            b = [q["top"] for q in r if q["name"] != "38"]
            out.append(
                dict(
                    n=n,
                    e=e,
                    low38=min(a),
                    high38=max(a),
                    alt_min=min(b),
                    alt_max=max(b),
                    gap=min(a) - max(b),
                    max_width=(min(a) - max(b)) / 2,
                )
            )
            if e == 0.001:
                print(n, np.round([min(a), max(b), min(a) - max(b)], 2))
        if n in [0.085, 0.115, 0.12, 0.126]:
            x = np.array([0.592 * (1 - n), n, 0.408 * (1 - n)])
            for name in names:
                for W in [100000, 24700]:
                    t = {0.085: 625.0, 0.115: 659.0, 0.12: 663.0, 0.126: 670.0}[n]
                    q = temperature(name, "LNK", x, W, t)
                    observations.append(
                        dict(
                            n=n,
                            name=name,
                            W=W,
                            T=t,
                            feed=fmt(x),
                            remaining=1 - q["liq"],
                            **q,
                        )
                    )
    save(OUT / "design.csv", out)
    save(OUT / "design_phases.csv", observations)


if __name__ == "__main__":
    main()

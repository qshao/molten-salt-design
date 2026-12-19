"""Conservative design bounds for the isothermal step, separate from total melting heat."""

import numpy as np
from itertools import permutations
from context42 import read, OUT, save, fmt
from certify42 import vec
from scipy.optimize import linprog


def forms():
    src = [
        q
        for t in ["shared_reactions", "directed_reactions", "soft_rx"]
        for q in read(OUT / (t + ".csv"))
    ]
    tab = {}
    for z in read(OUT / "reaction_check.csv"):
        k = z["model"]
        W = int(z["W"])
        if k not in ["38", "smallS", "smallH", "full1"] or z["case"] != "triple":
            continue
        q = next(
            v
            for v in src
            if v["name"] == k and int(v["W"]) == W and v["case"] == "triple"
        )
        Y = np.array([vec(s) for s in q["Y"].split("|")])
        r = vec(q["w"])
        A = np.linalg.inv(Y.T) / r[:, None]
        upper = np.vstack([A[r > 0], np.ones(3)])
        lower = np.vstack([A[r < 0], np.zeros(3)])
        B = np.array([u - v for u in upper for v in lower]) * float(z["H"])
        tab[k, W] = B
    return tab


def hull(F, Z):
    v = Z @ F.T
    return np.maximum(0, v.min(axis=(-1, -2))), np.maximum(
        0, v.max(axis=-2).min(axis=-1)
    )


def exact(F, x, e):
    # maximize the minimum of finitely many affine forms on the feed hexagon
    q = linprog(
        [0.0, 0.0, 0.0, -1.0],
        A_ub=np.c_[-F, np.ones(len(F))],
        b_ub=np.zeros(len(F)),
        A_eq=[[1, 1, 1, 0]],
        b_eq=[1.0],
        bounds=[(v - e, v + e) for v in x] + [(None, None)],
        method="highs",
    )
    assert q.success
    return max(0, -q.fun)


def main():
    tab = forms()
    n = np.arange(45, 161) * 0.001
    x = np.array([0.592 * (1 - n), n, 0.408 * (1 - n)]).T
    ids = np.where(abs(n - 0.09) < 1.0e-6)[0][0]
    rows = []
    for e in [0, 0.0005, 0.001, 0.002, 0.005]:
        z = x[:, None, :] + e * np.array(list(permutations([-1.0, 0.0, 1.0])))
        V = {p: hull(F, z) for p, F in tab.items()}
        for alt in [("smallS",), ("smallS", "smallH", "full1")]:

            def bound(ks):
                select = [p for p in tab if p[0] in ks]
                return np.minimum.reduce([V[k][0] for k in select]), np.maximum.reduce(
                    [V[k][1] for k in select]
                )

            a, b = bound(["38"])
            c, d = bound(alt)
            gap = np.maximum(a - d, c - b)
            for j, y in enumerate(n):
                if j in [ids, np.argmax(gap)]:
                    for k, F in tab.items():
                        hi = exact(F, x[j], e)
                        assert hi <= V[k][1][j] + 1.0e-6 and hi >= V[k][0][j] - 1.0e-6
                rows.append(
                    dict(
                        group="+".join(alt),
                        e=e,
                        n=round(y, 4),
                        x=fmt(x[j]),
                        a=a[j],
                        b=b[j],
                        c=c[j],
                        d=d[j],
                        gap=gap[j],
                        best=int(j == np.argmax(gap) and gap[j] > 0),
                    )
                )
            j = np.argmax(gap)
            print(
                e,
                len(alt),
                n[j],
                np.round([a[j], b[j], c[j], d[j], gap[j], gap[ids]], 1),
            )
    save(OUT / "resolution.csv", rows)


if __name__ == "__main__":
    main()

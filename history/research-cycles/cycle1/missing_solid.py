"""Restrict possible precipitate compositions with neighboring all-liquid feeds.

All candidate solid energies are eliminated. Use direct vertex enumeration
and a separate linear-program replay, without identifying a phase by error.
"""

from itertools import combinations
import numpy as np
from scipy.optimize import linprog
from context40 import DATA, MODEL, sp, save, OUT, fmt, states, envelope, drives


def get(law, i, t):
    q = DATA[i]
    return law(q.s, q.a, np.array(q.x), t)


def vertices(D):
    # Intersect the simplex with necessary drive inequalities.
    A = np.vstack([D, -np.eye(3)])
    V = []
    for i, j in combinations(range(len(A)), 2):
        M = np.array([A[i], A[j], np.ones(3)])
        if abs(np.linalg.det(M)) < 1.0e-8:
            continue
        v = np.linalg.solve(M, [0, 0, 1])
        if max(A @ v) < 1e-7 and all(np.linalg.norm(u - v) > 1e-8 for u in V):
            V.append(v)
    return np.array(V)


def test(tag, law, t, ids):
    target = ids[0]
    s = "NKC"
    m = get(law, target, t)
    D = np.array([get(law, i, t) - m for i in ids[1:]])
    V = vertices(D)
    assert len(V) >= 3
    q = DATA[target]
    plane, _, gap = envelope(s, "F", np.array(q.x), t)
    # Reducing each potential by the largest positive violation creates a
    # feasible supporting lower bound on the dry Gibbs energy everywhere.
    plane -= max(gap, 0) + 1e-5
    assert max(v[0] for v in states(s, "F", plane, t).values()) <= 1.0e-6
    pure = -np.array([drives(s, "F", np.zeros(3), t)[k] for k in s])

    def low(c):
        res = linprog(
            c, A_ub=D, b_ub=np.zeros(len(D)), A_eq=np.ones((1, 3)), b_eq=[1.0]
        )
        a = min(V @ c)
        assert res.success and abs(a - res.fun) < 1.0e-6
        return a

    base = dict(
        model=tag, T_K=t, target=target, lower_feeds="/".join(map(str, ids[1:]))
    )
    out = base.copy()
    for k, e in zip(s, np.eye(3)):
        out[k + "_min"] = low(e)
        out[k + "_max"] = -low(-e)
    out["min_below_pure_Jmol"] = low(pure - m)
    out["min_below_dry_Jmol"] = low(plane - m)
    out["vertices"] = len(V)
    rows = []
    if target == 751:
        for i in [4, 61, 71, 72, 75, 76]:
            assert DATA[i].t + 10 < t and DATA[i].s == "NC"
            v = get(law, i, t) - m[[0, 2]]
            # A mixture of NaF and CsF must obey all ternary cuts as well.
            lo, hi = out["N_min"], out["N_max"]
            margin = min(v[0] * p + v[1] * (1 - p) for p in (lo, hi))
            rows.append(
                dict(
                    **base,
                    NC_feed=i,
                    Na_margin=v[0],
                    Cs_margin=v[1],
                    min_margin_Jmol=margin,
                    excluded=int(margin > 1.0e-5),
                )
            )
    return (
        out,
        rows,
        [
            dict(
                **base,
                vertex=fmt(y),
                below_pure_Jmol=y @ (pure - m),
                below_dry_Jmol=y @ (plane - m),
            )
            for y in V
        ],
    )


def run():
    out = []
    edges = []
    poly = []
    for target, ids, T in [
        (750, [749, 752], 886.703431372549),
        (751, [749, 752, 754], 929.859880699268),
        (751, [15, 749, 750, 752, 753, 754], 929.859880699268),
        (751, [749, 752, 754], DATA[751].t - 10),
    ]:
        assert max(DATA[i].t + 10 for i in ids) < T <= DATA[target].t - 10
        for tag, m in [("Study38", MODEL), ("SP", sp)]:
            r, w, v = test(tag, m, T, [target, *ids])
            out.append(r)
            edges.extend(w)
            poly.extend(v)
            print(*[x if isinstance(x, str) else round(x, 4) for x in r.values()])
    save(OUT / "missing_solid.csv", out)
    save(OUT / "missing_NC.csv", edges)
    save(OUT / "missing_vertices.csv", poly)


if __name__ == "__main__":
    run()

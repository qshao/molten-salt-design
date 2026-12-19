"""Full records, source omission and group choices after the dilute failure."""

import numpy as np
from itertools import product
from ladder35 import read, save, R
from volume36 import LIB, check, base, ORDER, shift
from enclose36 import V1, V12
from cluster_checks36 import M, choose, MODES, folds, data
from audit36 import DATA, KEY, MASKS, WIDTH, TAG, ANION
from ten36 import BINARY, VALID, EXTRA, COLUMNS, stats
from cage36 import tangent

REF = {"V1": V1.key, "V12": V12.key}
TESTED = ["35", "SP", "S", "C1", "C3", "Cinf", "A3", "V1", "V12"]


def errors():
    p = {}
    solids = {}
    models = [q for q in TESTED if q not in ("V1", "V12", "A3")]
    rows = read("audit_points")
    for m in models:
        p[m] = np.full(len(DATA), np.nan)
        solids[m] = np.full(len(DATA), "", object)
        for row in rows:
            if row["law"] == m:
                i = int(row["id"])
                p[m][i] = float(row["error"])
                solids[m][i] = row["solid"]
    for m in ("A3", "V1", "V12"):
        q = "one_net_1" if m == "A3" else REF[m]
        p[m] = p["C1"].copy()
        solids[m] = solids["C1"].copy()
        for row in read("cluster_points" if m == "A3" else "volume_points"):
            if row["law"] == q:
                i = int(row["id"])
                p[m][i] = float(row["error"])
                solids[m][i] = row["solid"]
    for m in TESTED:
        assert np.isfinite(p[m][VALID]).all()
    return p, solids


def report():
    p, solid = errors()
    groups = dict(
        binary=BINARY,
        all_binary=VALID & ~M,
        larger=M,
        combined=VALID,
        variants=EXTRA,
        Cl=VALID & (ANION == "Cl"),
        F=VALID & (ANION == "F"),
        width=VALID & np.isfinite(WIDTH),
        Rb_preliminary=np.isin(np.arange(len(DATA)), [522, 523, 524]),
    )
    for tag in (
        "curve",
        "anchor",
        "triple",
        "transfer",
        "quad",
        "INL",
        "rb_other",
        "kang_heat",
        "kang_cool",
        "section_S5",
        "section_printed",
    ):
        groups[tag] = MASKS[tag]
    groups["primary"] = np.isin(TAG, ["anchor", "triple", "quad"])
    groups["tabulated"] = VALID & ~(MASKS["section_S5"] | MASKS["curve"])
    groups["tabulated_plus_Dixon"] = groups["tabulated"] | MASKS["Dixon_heat"]
    groups["without_ORNL_Rb"] = VALID & ~groups["Rb_preliminary"]
    groups["explicit_liquidus"] = (
        MASKS["Dixon_heat"]
        | np.isin(TAG, ["quad", "kang_heat", "kang_cool"])
        | (np.arange(len(DATA)) == 13)
    )
    groups["three"] = M & np.array([len(q.s) == 3 for q in DATA])
    groups["four"] = M & np.array([len(q.s) == 4 for q in DATA])
    groups["known_width"] = VALID & np.isfinite(WIDTH)
    groups["unknown_width"] = VALID & ~np.isfinite(WIDTH)
    sub = {name: mask & VALID for name, mask in groups.items()}
    for k in sorted(set(KEY[VALID])):
        groups[k] = VALID & (KEY == k)
    allrows = []
    points = []
    crossings = []
    tails = []
    for name in TESTED:
        e = p[name]
        for k, m in groups.items():
            miss = sum(np.any(abs(e[m & (KEY == g)]) >= 10) for g in np.unique(KEY[m]))
            j = np.flatnonzero(m)[np.argmax(abs(e[m]))]
            allrows.append([name, k, *stats(e, m), j, miss])
        for j in np.where(EXTRA)[0]:
            q = DATA[j]
            norm = e[j] / WIDTH[j]
            points.append(
                [
                    name,
                    j,
                    int(VALID[j]),
                    q.id,
                    q.s,
                    q.a,
                    q.tag,
                    q.source,
                    "/".join(map(str, q.x)),
                    q.t,
                    q.width,
                    q.t + e[j],
                    e[j],
                    int(abs(e[j]) < 10),
                    norm,
                    solid[name][j],
                ]
            )
        for k in ("combined", "all_binary", "transfer", "section_S5", "larger"):
            m = sub[k]
            for w in (3, 5, 10, 15, 20, 30, 40, 50, 60, 80, 100):
                tails.append(
                    [
                        name,
                        k,
                        w,
                        m.sum(),
                        (abs(e[m]) < w).sum(),
                        (abs(e[m]) >= w).sum(),
                        np.maximum(abs(e[m]) - w, 0).sum(),
                    ]
                )
            for ref in ("C1", "SP"):
                a1 = abs(e[m]) < 10
                a2 = abs(p[ref][m]) < 10
                crossings.append(
                    [
                        name,
                        k,
                        ref,
                        (a1 & a2).sum(),
                        (a1 & ~a2).sum(),
                        (a2 & ~a1).sum(),
                        (~a2 & ~a1).sum(),
                        (abs(e[m]) < abs(p[ref][m]) - 1.0e-5).sum(),
                        (abs(e[m]) > abs(p[ref][m]) + 1.0e-5).sum(),
                    ]
                )
    save(
        "final_temperatures",
        "law group " + COLUMNS + " worst_id systems_failed",
        allrows,
    )
    save(
        "final_points",
        "law id primary key s a tag source x T width predicted error under10 normalized phase",
        points,
    )
    save(
        "final_switch",
        "law group reference both gained lost neither closer farther",
        crossings,
    )
    save("final_tails", "law group threshold n pass fail total_excess", tails)


def probe():
    # Rerun the grid at all former extrema (rounded to 9 digits for identity).
    grid = {}
    for q in read("volume_limits"):
        x = np.round([float(q[k]) for k in ORDER], 9)
        x = np.maximum(x, 1.0e-11)
        x /= x.sum()
        t = float(q["T"])
        grid[q["a"], tuple(x), round(t, 7)] = 0
    for a, u, t in product(
        ("F", "Cl"), (0.002, 0.005, 0.01, 0.02, 0.05), (450.0, 750.0, 1000.0, 1500.0)
    ):
        for i in range(5):
            for j in range(5):
                if i == j:
                    continue
                for z in (0.15, 0.34, 0.5):
                    x = np.full(5, u)
                    x[i] = z
                    x[j] = 1 - z - 3 * u
                    grid[a, tuple(x), t] = 0
    minima = np.full(len(LIB), np.inf)
    at = [None] * len(LIB)
    for a, u, t in grid:
        x = np.array(u)
        D = tangent(x)
        B = np.eye(len(D.T)) + D.T @ base(ORDER, a, x, t) @ D
        low = check((ORDER, a, x, D, np.array([B]), [t]))[:, 0]
        for i in np.where(low < minima)[0]:
            minima[i] = low[i]
            at[i] = [a, t, *x]
    guards = {q["law"]: float(q["low"]) for q in read("volume_guard")}
    records = []
    for i, v in enumerate(LIB):
        records.append(
            [
                v.key,
                guards[v.key],
                len(grid),
                minima[i],
                *at[i],
                int(min(guards[v.key], minima[i]) > 0),
            ]
        )
    save("final_guard", "law initial cases low a T L N K R C pass", records)
    return {q[0] for q in records if q[-1]}


def reselect():
    good = probe()
    objects = [v.key for v in LIB if v.key in good]
    base = data()[0]
    idx = {q: i for i, q in enumerate(objects)}
    E = np.tile(base, (len(objects), 1))
    E[:, M] = np.nan
    for r in read("volume_points"):
        if r["law"] in idx:
            E[idx[r["law"]], int(r["id"])] = float(r["error"])
    assert np.isfinite(E[:, M]).all()
    traces = []
    totals = []
    controls = ["off_6_1_1", V1.key, V12.key]
    for scope, pool in [("screened", objects), ("certified", controls)]:
        e = E[[idx[s] for s in pool]]
        for mode in MODES:
            for typ in ("fit", "system", "cation", "anion"):
                v = base.copy()
                v[M] = np.nan
                for test, key, mask in [("fit", "all", M), *folds()]:
                    if test != typ:
                        continue
                    train = M & ~mask if test != "fit" else M
                    j = choose(e, train, mode)
                    for i in np.where(M & mask)[0]:
                        q = e[j, i]
                        traces.append(
                            [scope, mode, typ, key, i, pool[j], train.sum(), q]
                        )
                        if not np.isfinite(v[i]) or abs(v[i]) < abs(q):
                            v[i] = q
                for k, m in [
                    ("larger", M),
                    ("transfer", MASKS["transfer"]),
                    ("section_S5", MASKS["section_S5"]),
                    ("combined", VALID),
                ]:
                    totals.append([scope, len(pool), mode, typ, k, *stats(v, m)])
        for k, m in (("larger", M), ("combined", VALID)):
            v = e[abs(e).argmin(0), np.arange(len(DATA))]
            totals.append([scope, len(pool), "optimistic", "point", k, *stats(v, m)])
    save("final_folds", "scope mode omit held id law n_train error", traces)
    save("final_transfer", "scope choices mode omit group " + COLUMNS, totals)


def witness():
    x = np.array([0.34, 0.63, 0.01, 0.01, 0.01])
    D = tangent(x)
    s, a = ORDER, "Cl"
    rows = []
    for v in (LIB[0], V12, V1, next(q for q in LIB if q.key == "interchange_18_1_2")):
        for t in (750.0, 900.0, 1100.0, 1500.0):
            B = D.T @ (base(s, a, x, t) + shift(v, s, a, x)[2]) @ D + np.eye(4)
            eig, V = np.linalg.eigh(B)
            p = D @ V[:, 0]
            step = 1e-5

            def value(xp):
                return xp @ v(s, a, xp, t) / (R * t)

            curv = (value(x + step * p) + value(x - step * p) - 2 * value(x)) / step**2
            rows.append([v.key, s, a, t, *x, *p, eig[0], curv])
    save(
        "final_caution", "law s a T L N K R C vL vN vK vR vC eigenvalue curvature", rows
    )


if __name__ == "__main__":
    report()
    reselect()
    witness()

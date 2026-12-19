"""Discrete search of fixed, edge-local symbolic rules, with system and family omissions."""

from itertools import permutations
from functools import lru_cache
import numpy as np
from ladder35 import read, save, ANIONS, PHASES, composition, switch
from liquid36 import Law, evaluate
from solids36 import point, metrics, FIXED, IDEAL, SP, sp_terms

TERMS = ("none", "ind", "relax", "screen")
SHARED = [IDEAL] + [
    (mode, q)
    for mode in ["direct", "cluster"]
    for q in TERMS
    if mode == "cluster" or q != "none"
]
TREES = [
    ("cluster", (g, item, r))
    for g in ["geometry", "field", "binding"]
    for item, r in permutations(TERMS, 2)
]
SOFT = ("cluster", "smooth")
BY_DEGREE = [Law(IDEAL)] + [
    Law(rule, n) for n in (1, 2, 4, 6, 0) for rule in SHARED[1:] + TREES + [SOFT]
]
SCOPES = {
    "shared1": [Law(r) for r in SHARED],
    "tree1": [Law(r) for r in SHARED + TREES],
    "shared": [item for item in BY_DEGREE if item.rule in SHARED],
    "tree": [item for item in BY_DEGREE if item.rule != SOFT],
    "smooth": [item for item in BY_DEGREE if item.rule in (IDEAL, SOFT)],
    "chain": [Law(IDEAL)] + [Law(rule, 2) for rule in SHARED[1:] + TREES],
    "conservative": [item for item in BY_DEGREE if item.degree in (1, 2)],
    "complete": BY_DEGREE,
}
DIAGNOSTIC = [Law(FIXED, n, z) for n in (2, 4, 6) for z in ("energy", "full")]
ALL = BY_DEGREE + DIAGNOSTIC
LOOKUP = {item.key: item for item in ALL}
BINARY = PHASES[:12]
SYSTEM = np.array([q["system"] for q in BINARY])
ANION = np.array([q["anion"] for q in BINARY])


def load_heat(a):
    rows = []
    for q in read("fluoride_heat" if a == "F" else "drop", "inputs"):
        x = float(q["xLi"])
        if a == "Cl":
            x /= x + float(q["xK"])
        rows.append(
            (np.array([x, 1 - x]), float(q["T"]), float(q["H"]), float(q["width"]))
        )
    return rows


HEAT = {a: load_heat(a) for a in ANIONS}


@lru_cache(None)
def leaf(s, a, law):
    if not isinstance(law, Law):
        return law
    if law.rule not in TREES:
        return law
    gate, left, right = law.rule[1]
    return Law(
        ("cluster", left if switch(s, a, gate)[0, 1] else right),
        law.degree,
        law.share,
        law.z,
    )


@lru_cache(None)
def binary_score(index, law, kind="table", mode="mixed"):
    q = PHASES[index]
    s, a = q["system"], q["anion"]
    x = composition(q)
    t, solid, y = point(s, a, x, law, kind, mode)
    return t - float(q["T_K"]), solid, y


@lru_cache(None)
def heat_score(a, law):
    return np.array([evaluate("LK", a, x, t, law)[2] - y for x, t, y, w in HEAT[a]])


def data(laws, kind="table", mode="mixed", alt=False):
    indices = [i for i, q in enumerate(PHASES[:12])]
    if alt:
        indices = [
            max(
                i
                for i, r in enumerate(PHASES)
                if (r["system"], r["anion"]) == (q["system"], q["anion"])
            )
            for q in BINARY
        ]
    e = np.array(
        [
            [
                binary_score(
                    i, leaf(PHASES[i]["system"], PHASES[i]["anion"], law), kind, mode
                )[0]
                for i in indices
            ]
            for law in laws
        ]
    )
    return [e] + [
        np.array([heat_score(a, leaf("LK", a, law)) for law in laws]) for a in ANIONS
    ]


def masks(A, split="", block="", joint=True):
    phase = (
        SYSTEM != block
        if split == "pair"
        else ANION != block
        if split == "anion"
        else np.ones(12, bool)
    )
    return [phase] + [
        np.full(
            v.shape[1],
            joint
            and not (
                (split == "pair" and block == "LK") or (split == "anion" and block == a)
            ),
        )
        for a, v in zip(ANIONS, A[1:])
    ]


def criterion(A, mask):
    sums = []
    for v, m in zip(A, mask):
        if np.any(m):
            e = v[:, m]
            sums.extend((np.sqrt((e**2).mean(axis=1)), np.abs(e).max(axis=1)))
    vals = np.column_stack(sums)
    norm = vals / vals[0]
    norm[~np.isfinite(norm)] = np.inf
    return norm.max(axis=1), norm.mean(axis=1)


def choose(A, mask, ids):
    mx, av = criterion(A, mask)
    return min(ids, key=lambda i: (mx[i], av[i], i))


def splits(A, ids, joint):
    for split, group in [("pair", SYSTEM), ("anion", ANION)]:
        for block in np.unique(group):
            mask = masks(A, split, block, joint)
            yield split, block, choose(A, mask, ids), group == block, mask


def scores(v):
    return (*metrics(v),)


def ranked(laws, scopes, A, scenario="main"):
    out = []
    fold = []
    held = []
    heats = []
    for name, menu in scopes.items():
        ids = [laws.index(item) for item in menu]
        for joint in (True, False):
            k = [scenario, name, "joint" if joint else "phase"]
            mask = masks(A, joint=joint)
            best = choose(A, mask, ids)
            values = criterion(A, mask)
            summary = [*k, laws[best].key, values[0][best], *scores(A[0][best])]
            pooled = {"pair": np.full(12, np.nan), "anion": np.full(12, np.nan)}
            for split, block, j, test, train in splits(A, ids, joint):
                tag = [*k, split, block, laws[j].key]
                z = A[0][j, test]
                fold.append([*tag, *scores(z)])
                pooled[split][test] = z
                for idx in np.nonzero(test)[0]:
                    held.append([*tag, idx, SYSTEM[idx], ANION[idx], A[0][j, idx]])
                for h, a in enumerate(ANIONS, 1):
                    if (split == "pair" and block == "LK") or (
                        split == "anion" and block == a
                    ):
                        e = A[h][j]
                        w = np.array([q[3] for q in HEAT[a]])
                        heats.append(
                            [
                                *tag,
                                a,
                                *scores(e),
                                np.isfinite(w).sum(),
                                (abs(e) <= w).sum(),
                            ]
                        )
            for z in pooled.values():
                summary.extend(scores(z))
            summary.extend([*scores(A[1][best]), *scores(A[2][best])])
            out.append(summary)
    return out, fold, held, heats


def search():
    base = data(ALL)
    rows = []
    details = []
    v = criterion(base, masks(base))
    for i, law in enumerate(ALL):
        rows.append(
            [
                law.key,
                *scores(base[0][i]),
                *scores(base[1][i]),
                *scores(base[2][i]),
                v[0][i],
                v[1][i],
            ]
        )
        for k, q in enumerate(BINARY):
            s, a = q["system"], q["anion"]
            item = leaf(s, a, law)
            err, solid, y = binary_score(k, item)
            details.append(
                [
                    law.key,
                    k,
                    s,
                    a,
                    item.key,
                    q["T_K"],
                    float(q["T_K"]) + err,
                    err,
                    solid,
                    y,
                ]
            )
    save(
        "all_laws",
        "law phase_rms phase_max F_rms F_max Cl_rms Cl_max max_ratio mean_ratio",
        rows,
    )
    save(
        "all_phase", "law index system anion leaf observed calc error solid y", details
    )
    output = ranked(ALL, SCOPES, base)
    for scen, kind, mode, alt in [
        ("old", "janaf", "pure", False),
        ("pure", "table", "pure", False),
        ("solutions", "table", "solutions", False),
        ("printed", "table", "printed", False),
        ("alternative", "table", "mixed", True),
        ("delta", "delta", "mixed", False),
    ]:
        r = ranked(ALL, SCOPES, data(ALL, kind, mode, alt), scen)
        for block, extras in zip(output, r):
            block.extend(extras)
    for rows, (fn, cols) in zip(
        output,
        [
            (
                "search",
                "law max_ratio apparent_rms apparent_max pair_rms pair_max anion_rms anion_max F_rms F_max Cl_rms Cl_max",
            ),
            ("folds", "split block law rms peak"),
            ("held", "split block law index system anion error"),
            ("held_heat", "split block law anion rms peak widths inside"),
        ],
    ):
        save(fn, "scenario scope goal " + cols, rows)


def reference_curves(laws, grid=np.arange(1, 20) * 0.05):
    rows = []
    scores = []
    points = []
    for law in laws:
        pooled = []
        rms = []
        for (s, a), q in SP.items():
            if q["role"] not in ("cal", "repeat"):
                continue
            t = float(q["T_cal"])
            err = []
            for u in grid:
                x = np.array([u, 1 - u])
                y = sp_terms(s, a, x, t)[2]
                v = evaluate(s, a, x, t, leaf(s, a, law))[2]
                err.append(v - y)
                points.append([law.key, s, a, q["role"], u, t, y, v, v - y])
            k = np.argmax(np.abs(err))
            rows.append(
                [
                    law.key,
                    s,
                    a,
                    q["role"],
                    t,
                    *metrics(np.array(err)),
                    grid[k],
                    np.mean(err),
                ]
            )
            if q["role"] == "cal":
                pooled.extend(err)
                rms.append(metrics(err)[0])
        scores.append([law.key, *metrics(pooled), np.mean(rms), max(rms)])
    save("unseen_heat", "law system anion role T rms peak x_worst mean", rows)
    save("unseen_summary", "law rms peak mean_curve_rms worst_curve_rms", scores)
    save(
        "unseen_points",
        "law system anion role x_first T reference predicted error",
        points,
    )


def finalists():
    out = (
        [Law(IDEAL)]
        + [Law(FIXED, n) for n in (1, 2, 4, 6, 0)]
        + [Law(SOFT, n) for n in (1, 2, 4, 6, 0)]
        + DIAGNOSTIC
    )
    for q in read("search"):
        if q["scenario"] == "main":
            out.append(LOOKUP[q["law"]])
    return list(dict.fromkeys(out))


def transfer(laws):
    rows = []
    summ = []
    caps = []
    heats = []
    emf = []
    for law in laws:
        errors = []
        for i, q in enumerate(PHASES):
            s, a = q["system"], q["anion"]
            x = composition(q)
            t, solid, y = point(s, a, x, law)
            err = t - float(q["T_K"])
            errors.append(err)
            rows.append([law.key, i, s, a, q["source"], q["T_K"], t, err, solid, y])
        for lab, idx in [
            ("pairs", slice(0, 12)),
            ("triples", slice(12, 19)),
            ("quad", slice(19, 20)),
            ("alternatives", slice(20, 26)),
        ]:
            summ.append([law.key, lab, *metrics(errors[idx])])
        for a in ANIONS:
            v = heat_score(a, law)
            w = np.array([q[3] for q in HEAT[a]])
            ok = np.isfinite(w)
            heats.append(
                [
                    law.key,
                    a,
                    *metrics(v),
                    ok.sum(),
                    (abs(v) <= w).sum(),
                    *metrics(v[ok] / w[ok]),
                ]
            )
        for q in read("cp", "inputs"):
            from ladder35 import PURE, salts

            s = {"2": "LK", "4": "LC"}[q["partner"]]
            cp = np.array([float(PURE[k]["Cp1300"]) for k in salts(s, "F")])
            u, lo, hi, y, w = [
                float(q[k]) for k in ("xLi", "Tlo", "Thi", "Cp", "scale")
            ]
            x = np.array([u, 1 - u])
            pred = cp @ x + (
                evaluate(s, "F", x, hi, law)[2] - evaluate(s, "F", x, lo, law)[2]
            ) / (hi - lo)
            caps.append([law.key, s, u, lo, hi, y, w, pred, pred - y, (pred - y) / w])
        for q in read("na_activity", "inputs"):
            from ladder35 import R

            t = float(q["T"])
            x = float(q["xNa"])
            val = evaluate("NK", "Cl", [x, 1 - x], t, law)[0][0] - R * t * np.log(x)
            y = 1000 * float(q["muE_kJ"])
            emf.append([law.key, q["source"], x, t, y, val, val - y])
    save("transfer", "law index system anion locator observed calc error solid y", rows)
    save("panels", "law level rms peak", summ)
    save("heat", "law anion rms peak widths inside scaled_rms scaled_peak", heats)
    save("cp", "law system xLi lower upper observed width calc error scaled", caps)
    save("emf", "law source xNa T observed calc error", emf)


if __name__ == "__main__":
    search()
    laws = finalists()
    transfer(laws)
    reference_curves(laws)

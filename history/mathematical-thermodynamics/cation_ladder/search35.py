"""Cross-validation of discrete energy expressions without per-salt fitting."""

from itertools import combinations
import numpy as np
from ladder35 import (
    RULES,
    CODE,
    PHASES,
    ANIONS,
    read,
    save,
    name,
    state,
    composition,
    crossing,
    salts,
)


def metrics(v):
    return np.array([np.sqrt((v * v).mean()), np.abs(v).max()])


def choose(err, train):
    s = np.array([metrics(v[train]) for v in err])
    r = s / s[0]
    return int(np.lexsort((np.arange(len(s)), r.mean(1), r.max(1)))[0])


def heat():
    rows = []
    details = []
    for a in ANIONS:
        vals = read("fluoride_heat" if a == "F" else "drop", "inputs")
        for rule in RULES:
            e = []
            outside = []
            scale = []
            for r in vals:
                x = (
                    float(r["xLi"]) / (float(r["xLi"]) + float(r["xK"]))
                    if a == "Cl"
                    else float(r["xLi"])
                )
                t, y, w = map(float, [r["T"], r["H"], r["width"]])
                h = state("LK", a, [x, 1 - x], t, rule)[2]
                e.append(h - y)
                if np.isfinite(w):
                    outside.append(max(0.0, abs(h - y) - w))
                    scale.append((h - y) / w)
                details.append([a, name(rule), x, t, h, y, w, h - y])
            rows.append(
                [
                    a,
                    name(rule),
                    len(e),
                    *metrics(np.array(e)),
                    len(outside),
                    outside.count(0.0),
                    *metrics(np.array(outside)),
                    *metrics(np.array(scale)),
                ]
            )
    save(
        "heat",
        "anion rule n rms peak widths inside outside_rms outside_peak scaled_rms scaled_peak",
        rows,
    )
    save("calorimetry", "anion rule xLi T calculated measured width error", details)


def phase_matrix(z=6, cp=False):
    rows = []
    errors = []
    for rule in RULES:
        e = []
        for q in PHASES:
            s, a = q["system"], q["anion"]
            x = composition(q)
            t, solid = crossing(s, a, x, rule, z, cp)
            y = float(q["T_K"])
            e.append(t - y)
            rows.append([name(rule), s, a, q["source"], y, t, t - y, solid])
        errors.append(e)
    return np.array(errors), rows


def split(err, inds):
    a = np.array([PHASES[k]["anion"] for k in inds])
    sys = np.array([PHASES[k]["system"] for k in inds])
    return a, sys, err[:, inds]


def validate(err, inds, scenario):
    a, sys, e = split(err, inds)
    folds = []
    scores = []
    for key, lab in [("pair", sys), ("anion", a), ("full", np.full(len(sys), "all"))]:
        y = np.zeros(len(sys))
        for k in np.unique(lab):
            test = lab == k
            train = ~test if key != "full" else test
            j = choose(e, train)
            y[test] = e[j, test]
            folds.append(
                [
                    scenario,
                    key,
                    k,
                    name(RULES[j]),
                    *metrics(e[0, test]),
                    *metrics(y[test]),
                ]
            )
        scores.append([scenario, key, *metrics(e[0]), *metrics(y)])
    return folds, scores


def main():
    heat()
    err, rows = phase_matrix()
    save("points", "rule system anion locator observed predicted error primary", rows)
    folds = []
    scores = []
    binary = [i for i, q in enumerate(PHASES) if len(q["system"]) == 2 and i < 20]
    assert len(binary) == 12
    alt = [
        max(
            i
            for i, r in enumerate(PHASES)
            if (r["anion"], r["system"]) == (PHASES[k]["anion"], PHASES[k]["system"])
        )
        for k in binary
    ]
    for sc, z, cp in [
        ("base", 6, False),
        ("z4", 4, False),
        ("z8", 8, False),
        ("deltaCp", 6, True),
        ("alternate", 6, False),
    ]:
        m = err if z == 6 and not cp else phase_matrix(z, cp)[0]
        f, b = validate(m, alt if sc == "alternate" else binary, sc)
        folds.extend(f)
        scores.extend(b)
    save("folds", "scenario split held rule ideal_rms ideal_peak rms peak", folds)
    save("blocked", "scenario split ideal_rms ideal_peak rms peak", scores)
    j = choose(err, np.isin(np.arange(len(PHASES)), binary))
    table = []
    for k, q in enumerate(RULES):
        for level, ids in [
            ("pairs", binary),
            ("triples", range(12, 19)),
            ("quad", [19]),
        ]:
            table.append([name(q), int(k == j), level, len(ids), *metrics(err[k, ids])])
    save("summary", "rule selected level n rms peak", table)
    grid = []
    pop = []
    hier = []
    for a in ANIONS:
        for n in range(1, 5):
            for ids in combinations(CODE, n):
                s = "".join(ids)
                x = np.full(n, 1 / n)
                lab = "-".join(salts(s, a))
                ref = next(
                    (q for q in PHASES if q["system"] == s and q["anion"] == a), None
                )
                if n == 1:
                    source = "JANAF"
                    pred = None
                    obs = float(read("pure")[CODE.index(s) + 4 * ANIONS.index(a)]["Tm"])
                elif ref:
                    source = ref["source"]
                    obs = float(ref["T_K"])
                    pred = obs + err[j, PHASES.index(ref)]
                else:
                    source = "unscored"
                    obs = pred = None
                hier.append(
                    [
                        a,
                        n,
                        s,
                        lab,
                        source,
                        obs,
                        pred,
                        pred - obs if n > 1 and ref else None,
                    ]
                )
                for rule in RULES:
                    t = np.arange(600.0, 1501.0, 25.0)
                    _, v, h, p, closed = state(s, a, x, t, rule)
                    cap = (
                        state(s, a, x, t + 0.05, rule)[2]
                        - state(s, a, x, t - 0.05, rule)[2]
                    ) / 0.10
                    for k, T in enumerate(t):
                        grid.append(
                            [
                                a,
                                n,
                                s,
                                name(rule),
                                T,
                                v[k],
                                h[k],
                                cap[k],
                                closed[k],
                                1 - np.trace(p[k]),
                                1 - x @ x,
                            ]
                        )
                    for i, u in enumerate(ids):
                        for m, b in enumerate(ids):
                            pop.append(
                                [a, s, name(rule), u, b, p[28, i, m] / x[i], x[m]]
                            )
    save(
        "hierarchy", "anion cations system salts source observed predicted error", hier
    )
    save(
        "grid",
        "anion cations system rule T GE HE CpE closed unlike random_unlike",
        grid,
    )
    save("contacts", "anion system rule center neighbor conditional1300 random", pop)


if __name__ == "__main__":
    main()

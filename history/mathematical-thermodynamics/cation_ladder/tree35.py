"""Depth-one symbolic regression. Discrete choices use training systems only."""

from itertools import permutations
import numpy as np
from ladder35 import TERMS, RULES, PHASES, switch, name, read, save, composition, ANIONS
from motifs35 import root, cell
from search35 import metrics

GATES = ("geometry", "field", "binding")
TREES = [("cluster", (g, left, r)) for g in GATES for left, r in permutations(TERMS, 2)]
ALL = RULES + TREES


def label(rule):
    return "-".join(rule[1]) if rule in TREES else name(rule)


def resolve(s, a, rule):
    if rule not in TREES:
        return rule
    g, left, r = rule[1]
    return ("cluster", left if switch(s, a, g)[0, 1] else r)


def select(data, mask, allowed):
    # Equal weight to each available endpoint, relative to the ideal model.
    scores = []
    for e, m in zip(data, mask):
        if np.any(m):
            q = np.array([metrics(v[m]) for v in e])
            scores.append(q / q[0])
    score = np.hstack(scores)
    return min(allowed, key=lambda i: (score[i].max(), score[i].mean(), i))


def matrices(n):
    obs = PHASES[:12]
    # A single edge is active on each binary. Reuse the exact leaf predictions.
    table = {
        (q["system"], q["anion"], q["rule"]): float(q["error"])
        for q in read("motifs")
        if int(q["units"]) == n
    }
    phase = np.array(
        [
            [
                table[
                    q["system"], q["anion"], name(resolve(q["system"], q["anion"], r))
                ]
                for q in obs
            ]
            for r in ALL
        ]
    )
    data = [phase]
    for a in ANIONS:
        heat = []
        for q in read("fluoride_heat" if a == "F" else "drop", "inputs"):
            x = float(q["xLi"])
            if a == "Cl":
                x /= x + float(q["xK"])
            e = {
                r: cell("LK", a, [x, 1 - x], float(q["T"]), r, n)[2] - float(q["H"])
                for r in RULES
            }
            heat.append([e[resolve("LK", a, r)] for r in ALL])
        data.append(np.array(heat).T)
    return data


def evaluate(n):
    data = matrices(n)
    obs = PHASES[:12]
    scores = []
    folds = []
    held = []
    points = []
    routing = []
    heat = []
    bounded = [
        i
        for i, r in enumerate(ALL)
        if all(
            term in ("none", "ind", "relax", "screen")
            for term in (r[1][1:] if r in TREES else [r[1]])
        )
    ]
    for scope, allowed in [
        ("global", range(len(RULES))),
        ("tree", range(len(ALL))),
        ("bounded", bounded),
        ("bounded_global", [i for i in bounded if i < len(RULES)]),
    ]:
        for goal in ["phase", "joint"]:

            def train(exclude, split):
                return select(
                    data,
                    [np.array([q[split] != exclude for q in obs])]
                    + [
                        np.full(
                            len(v[0]),
                            goal == "joint"
                            and (a if split == "anion" else "LK") != exclude,
                        )
                        for a, v in zip(ANIONS, data[1:])
                    ],
                    allowed,
                )

            header = [n, scope, goal]
            sel = train(None, "system")
            rule = ALL[sel]
            extra = []
            for q in PHASES[:20]:
                s, a = q["system"], q["anion"]
                t, solid = root(s, a, composition(q), rule, n)
                err = t - float(q["T_K"])
                points.append([*header, label(rule), s, a, q["source"], t, err, solid])
                if len(s) > 2:
                    extra.append(err)
                else:
                    routing.append(
                        [*header, label(rule), s, a, name(resolve(s, a, rule))]
                    )
            scores.append(
                [
                    *header,
                    label(rule),
                    *metrics(data[0][sel]),
                    *metrics(np.array(extra[:7])),
                    extra[7],
                    *metrics(data[1][sel]),
                    *metrics(data[2][sel]),
                ]
            )
            for split in ["system", "anion"]:
                pred = np.full(12, np.nan)
                for block in sorted(set(q[split] for q in obs)):
                    j = train(block, split)
                    test = np.array([q[split] == block for q in obs])
                    pred[test] = data[0][j, test]
                    folds.append(
                        [*header, split, block, label(ALL[j]), *metrics(pred[test])]
                    )
                    for a, v in zip(ANIONS, data[1:]):
                        if (a if split == "anion" else "LK") == block:
                            w = np.array(
                                [
                                    float(q["width"])
                                    for q in read(
                                        "fluoride_heat" if a == "F" else "drop",
                                        "inputs",
                                    )
                                ]
                            )
                            heat.append(
                                [
                                    *header,
                                    split,
                                    a,
                                    label(ALL[j]),
                                    *metrics(v[j]),
                                    np.isfinite(w).sum(),
                                    (abs(v[j]) <= w).sum(),
                                ]
                            )
                folds.append([*header, split, "all", "pooled", *metrics(pred)])
                held.extend(
                    [*header, split, q["system"], q["anion"], e]
                    for q, e in zip(obs, pred)
                )
    return scores, folds, held, points, routing, heat


if __name__ == "__main__":
    two, three = evaluate(2), evaluate(3)
    for (file, cols), v, w in zip(
        [
            (
                "tree_scores",
                "rule pair_rms pair_peak triple_rms triple_peak quad_error F_rms F_peak Cl_rms Cl_peak",
            ),
            ("tree_folds", "split held rule rms peak"),
            ("tree_held", "split system anion error"),
            ("tree_points", "rule system anion locator predicted error solid"),
            ("routing", "rule system anion leaf"),
            ("tree_heat", "split anion rule rms peak widths inside"),
        ],
        two,
        three,
    ):
        save(file, "units scope goal " + cols, v + w)

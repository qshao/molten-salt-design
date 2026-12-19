"""Panel and ternary holdouts with fixed, averaged and shuffled priors."""

import numpy as np
from network34 import g, sc, ORDER, N, STRUCTURES, installed, read, save, nodes, label
from select33 import metrics, Check, data
from unittest.mock import patch
import select33


def conditions():
    eligibility = {}
    tests = []
    with patch.multiple(select33, read=read, N=N, TREES=sc.TREES):
        check = Check()
        for mode in ORDER:
            good = []
            for j in range(1 + len(STRUCTURES)):
                ix = nodes(j, mode)
                ok = check.valid(ix)
                good.append(ok)
                tests.append([mode, j, *ix, int(ok)])
            eligibility[mode] = np.array(good)
        save(
            "physics4",
            "i j k pressure min_eigen min_Cp drive726 drive732 pass",
            check.rows,
        )
    save("eligible", "mode id i j k pass", tests)
    return eligibility


def select(e, train, allowed, labs, policy):
    candidates = np.flatnonzero(allowed)
    assert candidates[0] == 0 and train.any()

    def score(mask):
        m = metrics(e[candidates][:, mask])
        assert np.isfinite(m).all()
        return m / m[0]

    loss = score(train)
    worst = loss.max(1)
    if policy == "protected":
        # Pareto guard on every training panel, using the same two metrics.
        for k in np.unique(labs[train]):
            worst = np.maximum(worst, score(train & (labs == k)).max(1))
    return int(candidates[np.lexsort((candidates, loss.mean(1), worst))[0]])


def datasets(rows, cut):
    with patch.object(select33, "N", N):
        base, e, d, f, labs = data(rows, cut)
    for mode in ORDER:
        ix = np.array([nodes(j, mode) for j in range(1 + len(STRUCTURES))])[:, f]
        yield mode, base, e[ix, np.arange(len(f))], d[ix, np.arange(len(f))], f, labs


def main():
    eligible = conditions()
    rows = read("predictions")
    summary = []
    folds = []
    markers = []
    raw = []
    details = []

    def stats(e, d):
        return [
            len(e),
            *metrics(e),
            int((abs(e) > 50.0).sum()),
            *metrics(d),
            int((d == 0).sum()),
        ]

    for cut in ["S5", "printed"]:
        for mode, base, e, d, f, labs in datasets(rows, cut):
            for j in np.flatnonzero(eligible[mode]):
                raw.append([cut, mode, j, *stats(e[j], d[j])])
            for split, group in [
                ("curve", labs),
                ("system", np.array(g.SYS)[f]),
                ("full", np.full(len(f), "all")),
            ]:
                for policy in (
                    ["pooled", "protected"] if mode == "physical" else ["pooled"]
                ):
                    idx = np.full(len(f), -1)
                    for k in np.unique(group):
                        test = group == k
                        train = ~test if split != "full" else test
                        j = select(e, train, eligible[mode], labs, policy)
                        idx[test] = j
                        folds.append(
                            [
                                cut,
                                mode,
                                policy,
                                split,
                                k,
                                j,
                                label(j),
                                *metrics(e[0, test]),
                                *stats(e[j, test], d[j, test]),
                            ]
                        )
                    assert idx.min() >= 0
                    u = e[idx, np.arange(len(f))]
                    v = d[idx, np.arange(len(f))]
                    summary.append(
                        [cut, mode, policy, split, eligible[mode].sum(), *stats(u, v)]
                    )
                    for h, s in enumerate(g.SYS):
                        details.append(
                            [cut, mode, policy, split, s, *stats(u[f == h], v[f == h])]
                        )
                    if mode in ("physical", "mean", "equal"):
                        for i, q in enumerate(base):
                            markers.append(
                                [
                                    cut,
                                    mode,
                                    policy,
                                    split,
                                    q["system"],
                                    q["panel"],
                                    q["row"],
                                    idx[i],
                                    q["T"],
                                    float(q["T"]) + u[i],
                                    u[i],
                                    v[i],
                                ]
                            )
    keys = "cut mode policy split "
    fields = "n rms peak over50 outside_rms outside_peak overlap"
    save("scores", keys + "eligible " + fields, summary)
    save("folds", keys + "block id label base_rms base_peak " + fields, folds)
    save("markers", keys + "system panel row id T predicted error outside", markers)
    save("systems", keys + "system " + fields, details)
    save("all_scores", "cut mode id " + fields, raw)


if __name__ == "__main__":
    with installed():
        main()

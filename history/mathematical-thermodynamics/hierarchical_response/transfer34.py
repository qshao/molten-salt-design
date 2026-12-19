"""Exploratory binary-only choice, then repeat blocked symbolic search."""

import numpy as np
from network34 import (
    g,
    sc,
    bd,
    read,
    save,
    nodes,
    installed,
    model,
    STRUCTURES,
)
from selection34 import datasets, select, metrics
from audit34 import EDGES, replace, models31, patch


def pick():
    opts = []
    for key in ("all", "upper", "square", "SP"):
        table = []
        for nc in EDGES:
            q = [r for r in read("binary") if r["edge"] == nc and r["source"] != key]
            table.append(
                [
                    *metrics(np.array([float(r["error"]) for r in q])),
                    *metrics(np.array([float(r["outside"]) for r in q])),
                ]
            )
        a = np.array(table)
        risk = (a[:, :2] / a[0, :2]).max(1)
        opts.extend(
            [
                [key, nc, *v, z, int(i == risk.argmin())]
                for i, (nc, v, z) in enumerate(zip(EDGES, a, risk, strict=True))
            ]
        )
    save(
        "edge_selection",
        "included_all_or_omitted edge rms peak outside_rms outside_peak risk selected",
        opts,
    )
    return next(r[1] for r in opts if r[0] == "all" and r[-1])


def evaluate(nc):
    ids = np.array([nodes(j) for j in range(1 + len(STRUCTURES))])
    # The prediction solver and Hessian must use the new background on every face.
    background = replace(g.MAIN, nc=nc)
    with (
        patch.object(sc, "MAIN", background),
        patch.object(models31, "MAIN", background),
    ):
        table = []
        pred = []
        guard = []
        stats = []
        folds = []
        for f, s in enumerate(g.SYS):
            floor, cp = sc.safety(f)
            x, y, lab = g.arrays(sc.panel(f))
            for batch in np.array_split(np.arange(len(ids)), 4):
                result = sc.roots(f, ids[batch, f], x.reshape(-1, 3)).reshape(
                    len(batch), -1, 3
                )
                for j, z in zip(batch, result, strict=True):
                    k = ids[j, f]
                    good = np.isfinite(z).all() and min(floor[k], cp[k]) > 0
                    table.append([s, j, k, floor[k], cp[k], int(good)])
                    if good:
                        for i, t in enumerate(z):
                            pred.append(
                                dict(
                                    system=s,
                                    row=i,
                                    cut=lab[i, 2],
                                    panel=lab[i, 0],
                                    id=str(k),
                                    residual=t[0] - y[i, 0],
                                    outside=max(
                                        0, t.min() - y[i, 2], y[i, 1] - t.max()
                                    ),
                                    predicted=t[0],
                                    T=y[i, 0],
                                )
                            )
        grid = list(sc.physical_grid("LNKC", range(3)))
        eligible = []
        for j, ix in enumerate(ids):
            c = model(j).crust("LNKC")
            min_eig = min(
                np.linalg.eigvalsh(
                    a + sum(parts[f][0][k] for f, k in enumerate(ix))
                ).min()
                for x, t, a, b, parts in grid
            )
            min_cp = min(
                (b + sum(parts[f][1][k] for f, k in enumerate(ix))).min()
                for x, t, a, b, parts in grid
            )
            pressure = g.pressure(c.model.build(g.FEED).partials(900.0)[0, -1])
            hot = c.prepare(g.feed(0.1))
            low, high = max(hot(726.5)), max(hot(732.5))
            ok = (
                min_eig > 0
                and min_cp > 0
                and 0.502 <= pressure <= 0.538
                and low >= 0 >= high
                and all(r[-1] for r in table if r[1] == j)
            )
            eligible.append(ok)
            guard.append([j, min_eig, min_cp, pressure, low, high, int(ok)])
        save("edge_faces", "system id node min_eigen min_Cp usable", table)
        save("edge_guard", "id min_eigen min_Cp pressure drive726 drive732 pass", guard)
        seen = set()
        for cut in ("S5", "printed"):
            mode, base, e, d, f, labs = next(datasets(pred, cut))
            for split, group in [
                ("curve", labs),
                ("system", np.array(g.SYS)[f]),
                ("full", np.full(len(f), "all")),
            ]:
                for policy in ("pooled", "protected", "edge_only"):
                    chosen = np.full(len(f), -1)
                    for k in np.unique(group):
                        test = group == k
                        train = ~test if split != "full" else test
                        j = (
                            select(e, train, eligible, labs, policy)
                            if policy != "edge_only"
                            else 0
                        )
                        chosen[test] = j
                        seen.add(j)
                        folds.append(
                            [
                                nc,
                                cut,
                                policy,
                                split,
                                k,
                                j,
                                *metrics(e[j, test]),
                                *metrics(e[0, test]),
                            ]
                        )
                    u = e[chosen, np.arange(len(f))]
                    v = d[chosen, np.arange(len(f))]
                    stats.append(
                        [
                            nc,
                            cut,
                            policy,
                            split,
                            sum(eligible),
                            *metrics(u),
                            *metrics(v),
                            (v == 0).sum(),
                            (abs(u) > 50).sum(),
                        ]
                    )
        save(
            "transfer",
            "edge cut policy split eligible rms peak outside_rms outside_peak overlap over50",
            stats,
        )
        save(
            "transfer_folds",
            "edge cut policy split block id rms peak edge_rms edge_peak",
            folds,
        )
        checks = []
        for j in sorted(seen):
            for f, s in enumerate(g.SYS):
                x = g.arrays(sc.panel(f))[0][:, 0]
                c = model(j).crust(s)
                t = g.highest(c.prepare(x), lo=550.0, scan=True)[0]
                z = np.array(
                    [
                        q["predicted"]
                        for q in pred
                        if q["system"] == s and int(q["id"]) == ids[j, f]
                    ]
                )
                assert np.max(abs(z - t)) < 2.0e-5
                checks.append([nc, j, s, len(z), np.max(abs(z - t))])
        save("transfer_scan", "edge id system n delta", checks)


def expanded_bound():
    # Each added NC term is independent of the archived ordering coefficients.
    records = []
    direct = []
    for t, h in [(651.75, 671.2), (645.45, 666.2), (659.15, 661.2)]:
        a, b, c, d, s, u = bd.blocks(t, h)
        v = a + sum(
            mat[[nodes(j)[f] for j in range(len(STRUCTURES) + 1)]]
            for f, mat in enumerate([b, c, d])
        )
        terms = []
        for nc in EDGES:
            base = replace(g.MAIN, nc=nc)
            e = bd.vector(base.crust("LNKC").model, t, h, 732.5)
            terms.append(np.r_[e, -e[-1]] - a[0])
        m = [v, np.array(terms), s, u]
        for nc, r in zip(EDGES, terms, strict=True):
            for j, y in enumerate(v):
                z = y + r + s[:, None, :] + u[None, :, :]
                direct.append(
                    [t, h, nc, j, *[z[..., :n].min(2).max() for n in (4, 6, 8)]]
                )

        for n in (4, 6, 8):
            w = bd.separate(m, n)
            maxima = [(q @ w).max() for q in m]
            records.append([t, h, n, sum(maxima), *w, *maxima])
    save("expanded_direct", "low high edge id four six eight", direct)
    save(
        "expanded",
        "low high constraints bound V Li K LC hotN hotK upperCs lowerCs liquid edge solid path",
        records,
    )


if __name__ == "__main__":
    with installed():
        evaluate(pick())
        expanded_bound()

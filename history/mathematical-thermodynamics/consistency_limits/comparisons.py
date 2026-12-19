"""Matched binary standards, equal-source risk and leave-one-source diagnostics."""

import numpy as np
from base27 import PARAMS, CENTER, save, data, LK
from historical import reference, values
from tail import grades, full
from cage_scores import predict, residual
from phase import markers, edge
from motif_check import line
from cages import GATES

MODELS = ("fixed", "add", "pair", "trace", "dipole", "joint", "ind_trace", "ind_dipole")
WIDTH = np.array([4.6, 5.8, 5.5])


def comparison():
    rows = []
    it = []
    keys = ("assessment", "inverse", "rotor", *MODELS)
    x, y = markers()[1]
    for name in keys:
        if name in MODELS:
            m = GATES[name]
            g, native = residual(m)
            v = {k: w[CENTER : CENTER + 1] for k, w in g.items()}
            h = native[CENTER]
            ph = (line(edge(x, LK), "flat", PARAMS, m) - y)[CENTER]
        else:
            z = reference(name)
            q = {t: values(name, a, t)[1] - b for t, (a, b, _) in data().items()}
            h = np.concatenate(list(q.values()))
            v = {f"H{t}": (q[t] / w)[None, :] for t, (_, _, w) in data().items()}
            v["Cp_beil"] = (z["Cp_beil"] / WIDTH)[None, :]
            ph = z["LiK_liquidus"]
        r = np.array([grades(u)[0, 0] for u in v.values()])
        rows.append(
            [
                name,
                *full(v)[0],
                np.mean(r**2) ** 0.5,
                *grades(h)[:3],
                *grades(ph)[:3],
                *r,
            ]
        )
        for g, w in v.items():
            u = grades(w)[0]
            it.append([name, g, w.size, *u])
    save(
        "common_binary",
        "law rms max top3 over1 over1p5 over2 worst_group mean_group equal_rms J_rms J_max J_top3 K_rms K_max K_top3 H1121 H1176 H1360 Cp_beil",
        rows,
    )
    save("common_groups", "law group n rms max top3 over1 over1p5 over2", it)


def threshold():
    rows = []
    risk = []
    attribution = []
    for name in MODELS:
        m = GATES[name]
        _, _, h, b = predict(m, "flat")
        g, _ = residual(m)
        g.update(assay=(b[:, None] - 749.05) / 2.1, fusion=(h[:, None] - 18180) / 630.0)
        a = full(g)
        r = np.column_stack([grades(v)[:, 0] for v in g.values()])
        e = np.column_stack(list(g.values()))
        s = np.sort(abs(e), axis=1)[:, ::-1]
        for group in (0.90, 1.0, 1.1, 1.25):
            for max1 in (1.5, 1.75, 2.0, 2.25):
                for max2 in (1.25, 1.5, 1.75):
                    if max2 > max1:
                        continue
                    ok = (
                        (r.max(axis=1) <= group) & (s[:, 0] <= max1) & (s[:, 1] <= max2)
                    )
                    rows.append([name, group, max1, max2, sum(ok), int(ok[CENTER])])
        for tag, w in [
            ("point_rms", a[:, 0]),
            ("equal_group_rms", np.sqrt(np.mean(r**2, axis=1))),
            ("worst_group", a[:, 6]),
            ("top3", a[:, 2]),
            ("worst", a[:, 1]),
            ("second", s[:, 1]),
            ("third", s[:, 2]),
        ]:
            risk.append(
                [
                    name,
                    tag,
                    w[CENTER],
                    np.mean(w),
                    *np.quantile(w, [0.5, 0.9, 0.95]),
                    max(w),
                    np.mean(np.sort(w)[-45:]),
                ]
            )
        bad = abs(e) > 1.5
        for k, vs in g.items():
            p = grades(vs)
            attribution.append(
                [
                    name,
                    k,
                    vs.shape[1],
                    *p[CENTER, :3],
                    p[:, 0].max(),
                    p[:, 1].max(),
                    sum(p[:, 0] > 1),
                    sum((p[:, 0] > 1) & (a[:, 4] <= 1) & (a[:, 5] == 0)),
                    sum((p[:, 1] > 1.5) & (bad.sum(axis=1) > 1)),
                ]
            )
    save("thresholds", "gate max_group first second count central_pass", rows)
    save("risk", "gate statistic central mean median p90 p95 worst worst45_mean", risk)
    save(
        "failure_sources",
        "gate group n rms max top3 grid_rms grid_max fail_rms fail_rms_low_tail repeated",
        attribution,
    )


if __name__ == "__main__":
    comparison()
    threshold()

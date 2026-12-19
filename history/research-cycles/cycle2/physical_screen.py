"""Endpoint constraints, insertion paths, then common historical scores."""

import numpy as np
import multiprocessing as mp
from context41 import OUT, DATA, IDS, save, tables, compare, states, drives
from surfaces import Model, ALL
from insertion import evaluate, solidK
from environments import catalog
from face_exchange import series, predict, lookup, panel_scores


def controls():
    return {"study38": Model(), "SP": Model(ALL, ())}


def screen(models, prefix):
    rows = []
    a, b = [np.array(DATA[i].x) for i in [517, 523]]
    for name, m in models.items():
        for W in [2500, "collective"]:
            u = 2.25 if W == 2500 else 1.8
            h = 724.15
            L = 703.15
            r = 1 / 3
            p = (4 + r) / (5 + u)
            v = b - 4 * (a - b)
            z = a + u * (a - b)
            mid = b + r * (a - b)

            def F(t, x):
                d = drives("LKR", "F", np.zeros(3), t)
                return m("LKR", "F", x, t) + np.array([d[k] for k in "LKR"])

            def g(t, x, y):
                w = x[1] / (1 - x[0])
                val, der = solidK(w, t, W)
                return (1 - y[0]) * val + (y[1] - w * (1 - y[0])) * der

            liquid = p * z @ F(h, a) + (1 - p) * v @ F(h, b) - mid @ F(h, mid)
            solid = p * g(h, z, z) + (1 - p) * g(h, v, v) - g(h, b, mid)
            gap = liquid - solid
            hot = mid @ F(h, mid) - g(h, b, mid)
            cold = mid @ F(L, mid) - g(L, b, mid)
            dr = []
            for i in [517, 523, 524]:
                q = DATA[i]
                x = np.array(q.x)
                T = q.t + 10
                dr.append(
                    max(
                        f for f, y in states(q.s, q.a, m(q.s, q.a, x, T), T, W).values()
                    )
                )
            xx = np.array(DATA[524].x)
            sc = evaluate(m, xx, 904.15, W)
            rows.append(
                dict(
                    model=name,
                    W=W,
                    D517=dr[0],
                    D523=dr[1],
                    D524=dr[2],
                    total_pass=sum(v <= 0 for v in dr),
                    J=liquid,
                    C=solid,
                    gap=gap - hi2lo(hot, cold),
                    cold=cold,
                    hot=hot,
                    required_H=L * gap / (h - L),
                    actual_H=(h * cold - L * hot) / (h - L),
                    trial_H=m.state("LKR", "F", mid, h).enthalpy,
                    trial_cp=m.state("LKR", "F", mid, h).cp,
                    **sc,
                )
            )
    save(OUT / (prefix + "constraints.csv"), rows)
    return rows


def hi2lo(hot, cold):
    return cold - hot


def one(task):
    tag, m = task
    return [
        dict(
            id=i,
            system=s + "-" + a,
            n_cations=len(s),
            T_K=t,
            model=tag,
            **predict(m, s, a, x, t),
        )
        for i, s, a, x, t in series()
        if len(s) > 2 or tag in ("study38", "SP")
    ]


def summarize(models, prefix, n=3):
    with mp.Pool(n) as pool:
        groups = pool.map(one, models.items())
    rows = [r for g in groups for r in g]
    base = lookup(rows)
    for tag, m in models.items():
        if tag not in controls():
            for i, s, a, x, t in series():
                if len(s) == 2:
                    rows.append({**base[i, "study38"], "model": tag})
    ref = lookup(rows)
    assert len(rows) == len(ref) == 396 * len(models)
    ss = []
    tab = []
    for r in rows:
        b = ref[r["id"], "study38"]
        r["delta_K"] = r["predicted_K"] - b["predicted_K"]
        r["delta_drive"] = r["drive"] - b["drive"]
        r["change_phase"] = int(r["phase"] != b["phase"])
    for tag in models:
        for scope, ids in [
            ("full", IDS),
            ("higher", [i for i in IDS if len(DATA[i].s) > 2]),
            ("ternaries", [i for i in IDS if len(DATA[i].s) == 3]),
            ("four", [i for i in IDS if len(DATA[i].s) == 4]),
        ]:
            ss.append(panel_scores(ref, tag, ids, scope))
        for i, s, a, x, t, width, src, mode, table, orig in tables():
            tab.append(
                dict(
                    **ref[i, tag],
                    width_K=width,
                    family=src,
                    mode=mode,
                    original=orig,
                    table=table,
                )
            )
    save(OUT / (prefix + "temperatures.csv"), rows)
    save(OUT / (prefix + "scores.csv"), ss)
    save(OUT / (prefix + "numerical.csv"), compare(tab))
    for r in ss:
        if r["panel"] == "full":
            print(
                r["model"],
                *[
                    round(r[k], 3)
                    for k in (
                        "rms_K",
                        "equal_system_rms_K",
                        "peak_K",
                        "below10",
                        "above40",
                        "severe_new",
                        "all_pass",
                        "min_curvature",
                    )
                ],
            )


if __name__ == "__main__":
    ms = {**controls(), **catalog()}
    c = screen(ms, "local_")
    for row in c:
        if row["W"] == 2500:
            print(
                row["model"],
                *[
                    round(row[k], 1)
                    for k in ("D517", "D523", "D524", "J", "gap", "trial_H", "trial_cp")
                ],
                flush=True,
            )
    summarize(ms, "local_")

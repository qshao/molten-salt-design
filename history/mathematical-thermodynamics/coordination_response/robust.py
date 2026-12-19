"""Matched comparisons across observables and inheritance scenarios.

For each pairing report both useful and adverse outcomes. No common unit or
confidence distribution is assigned to the native phase and enthalpy errors.
"""

import csv
from collections import defaultdict
import numpy as np

from probe import scenarios, observations
from intervals import OUT, save
from tail import reference_rows, arr, PRIMARY, grades, full
from environment import ANCHOR, ANCHOR_ADD, ANCHOR_T, correction
from phase import edge, markers, NOMINAL, ASSAY
from evaluate import value
from population import FIXED
from sharing import CENTRAL


def rows(fn):
    with (OUT / (fn + ".csv")).open() as f:
        return list(csv.DictReader(f))


def paired():
    records = defaultdict(list)
    columns = "rms worst top3 phase_rms phase_worst phase_top3 raw_rms raw_worst raw_top3".split()
    for p in rows("grid_balance"):
        records[p["model"]].append(p)

    def matrix(m):
        return np.array([[float(p[k]) for k in columns] for p in records[m]])

    result = []
    summary = []
    base = matrix("fixed")
    for m, q in records.items():
        assert [(p["i"], p["j"]) for p in q] == [
            (p["i"], p["j"]) for p in records["fixed"]
        ]
        x = matrix(m)
        d = x - base
        for k, f in enumerate(columns):
            v = d[:, k]
            result.append(
                [
                    m,
                    f,
                    len(v),
                    np.sum(v < -1.0e-7),
                    np.sum(v > 1.0e-7),
                    min(v),
                    np.median(v),
                    max(v),
                ]
            )
        y = np.array(
            [
                [
                    float(p[k])
                    for k in ("above1", "above1p5", "above2", "worst_source_rms")
                ]
                for p in q
            ]
        )
        summary.append(
            [
                m,
                len(q),
                *np.sum(
                    [
                        np.all(d[:, a:b] < -1.0e-7, axis=1)
                        for a, b in ((0, 3), (3, 6), (6, 9), (0, 6), (0, 9))
                    ],
                    axis=1,
                ),
                x[:, 0].max(),
                x[:, 1].max(),
                x[:, 2].max(),
                *(y[:, :3] >= 2).sum(axis=0),
                *(y[:, :3].max(axis=0)),
                y[:, 3].max(),
                sum((y[:, 1] <= 1) & (y[:, 2] == 0) & (y[:, 3] <= 1)),
            ]
        )
    save("paired", "model metric n improved worsened low median high", result)
    save(
        "robust",
        "model n win_panel win_phase win_raw win_panel_phase win_everything max_rms max_worst max_top3 multiple1 multiple1p5 multiple2 max_n1 max_n1p5 max_n2 max_group_rms screen",
        summary,
    )


def influence():
    groups = reference_rows()
    out = []
    errors = []
    details = []
    for label, s in groups.items():
        p = [p for k in PRIMARY[:3] for p in s[k]]
        residual = arr(p)
        t = arr(p, "Tlo")
        x = arr(p, "xLi")
        for i, v in enumerate(p):
            w = np.ones(len(p), bool)
            w[i] = False
            out.append(
                [
                    label,
                    t[i],
                    x[i],
                    residual[i],
                    residual[i] ** 2 / (residual @ residual),
                    *grades(residual[w])[:3],
                ]
            )
        for k, f in [
            ("hot", t > 1121),
            ("cool", t == 1121),
            ("remainder", abs(x - 0.0971) > 1.0e-5),
        ]:
            errors.append(
                [
                    label,
                    k,
                    sum(f),
                    residual[f] @ residual[f] / (residual @ residual),
                    *grades(residual[f])[:3],
                ]
            )
        for omitted in ("none", *PRIMARY):
            subsets = {}
            for key in PRIMARY:
                if key == omitted:
                    continue
                v = arr(s[key], "scaled")
                subsets[key] = v[np.isfinite(v)][None, :]
            r = full(subsets)[0]
            details.append(
                [label, omitted, sum(x.size for x in subsets.values()), *r[:3], *r[6:]]
            )
    save(
        "influence",
        "model T xLi residual share_raw_SSE rms_others max_others top3_others",
        out,
    )
    save("native_sources", "model group n share_raw_SSE rms worst top3", errors)
    save(
        "omit_one_group",
        "model omitted n rms max top3 max_group_rms mean_group_rms",
        details,
    )
    result = []
    by = defaultdict(dict)
    for p in rows("stress_scales"):
        by[(p["cold"], p["hot"], p["with_assay"])][p["model"]] = np.array(
            [float(p[k]) for k in ("rms", "worst", "top3", "worst_source_rms")]
        )
    for m in groups:
        for batch in ("0", "1"):
            losses = np.array(
                [v[m] - v["fixed"] for k, v in by.items() if k[2] == batch]
            )
            result.append(
                [
                    m,
                    batch,
                    len(losses),
                    *(losses < -1.0e-9).sum(axis=0),
                    sum((losses[:, :3] < -1.0e-9).all(axis=1)),
                    *losses.max(axis=0),
                ]
            )
    save(
        "width_wins",
        "model batch n rms worst top3 group all_three rms_change_max worst_change_max top3_change_max group_change_max",
        result,
    )


def observation_levels():
    ids, params = scenarios()
    out = []
    for model in (FIXED, ANCHOR_ADD, ANCHOR):
        for name, (x, t, y, b) in observations().items():
            if name == "liquidus":
                continue
            e = value(edge(x, (0, 2)), t[0], params, model)[0] - y
            for i, u in enumerate(x):
                v = e[:, i]
                a = abs(v) / b[i]
                out.append(
                    [
                        model.name,
                        t[i],
                        u,
                        b[i],
                        v.min(),
                        v.max(),
                        abs(v).max(),
                        *(
                            list(np.sum(a[:, None] > [1.0, 1.5, 2.0], axis=0))
                            + [a.max()]
                            if np.isfinite(b[i])
                            else [""] * 4
                        ),
                        sum(abs(e).argmax(axis=1) == i),
                    ]
                )
    save(
        "point_grid",
        "model T xLi width low high largest n_over1 n_over1p5 n_over2 worst_scaled worst_in_series",
        out,
    )


def shift():
    x, y = markers()[1]
    z = np.vstack([edge(x, (0, 2)), ASSAY, NOMINAL])
    out = []
    from probe import R
    from environment import WEIGHT

    for t in [732.9, 760.15, ANCHOR_T, 766.15, 783.15, 818.15, 900.0, 1000.0]:
        ref = correction(z, t, WEIGHT)
        q = ref.d[:, 1:] / (R * t)

        def f(u):
            # Use the weighted-field activity directly to preserve the solid solution terms.
            from evaluate import fusion

            mu = value(z, u, CENTRAL, WEIGHT)[1]
            with np.errstate(divide="ignore"):
                li, n, k = np.moveaxis(
                    np.log(z) + (fusion(u) + mu) / (R * np.asarray(u)[..., None]) - q,
                    -1,
                    0,
                )
            return np.maximum.reduce(
                [
                    li,
                    np.logaddexp(n, li - 18895 / (R * u)),
                    np.logaddexp(k, n - 24770 / (R * u)),
                ]
            )

        lo, hi = 700.0, 1360.0
        for _ in range(41):
            mid = (lo + hi) / 2
            low = f(mid) > 0
            lo, hi = np.where(low, mid, lo), np.where(low, hi, mid)
        e = mid[:-2] - y
        out.append([t, *grades(e)[:3], np.mean(e), *mid[-2:]])
    save(
        "reference_sensitivity",
        "T_ref phase_rms phase_max top3 bias batch_T nominal_T",
        out,
    )


def strict():
    """Count each model and inherited parameter pair exactly once across both grids."""
    table = defaultdict(dict)
    for r in rows("grid_balance"):
        table[r["model"]][r["i"], r["j"]] = float(r["H_worst"])
    for r in rows("scenarios"):
        if r["source"] != "scaled":
            continue
        group = table[r["model"]]
        key = r["i"], r["j"]
        value = float(r["worst"])
        assert abs(group.get(key, value) - value) < 1e-6
        group[key] = value
    pairs = set(scenarios()[0])
    assert len(table) == 30
    summary = []
    for name, records in sorted(table.items()):
        assert set(records) == pairs
        a = np.array(list(records.values()))
        assert np.all(np.isfinite(a))
        summary.append(
            [
                name,
                len(a),
                a.min(),
                np.median(a),
                a.max(),
                *(sum(a <= v) for v in [1.0, 1.5, 1.75, 2.0]),
            ]
        )
    save(
        "strict_enthalpy",
        "model scenarios min_worst median_worst max_worst all1 all1p5 all1p75 all2",
        summary,
    )


if __name__ == "__main__":
    strict()
    paired()
    influence()
    observation_levels()
    shift()

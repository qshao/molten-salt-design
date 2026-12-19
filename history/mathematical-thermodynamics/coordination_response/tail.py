"""Ranking diagnostics for balanced performance. Preserve heterogeneous measurement scales."""

import csv
from collections import defaultdict

import numpy as np
from intervals import save, OUT
from probe import observations, scenarios
from phase import edge, markers, ASSAY, NOMINAL
from scores import LK
from population import PURE_CP, FIXED, TILT, DENS
from environment import VARIANTS
from evaluate import value, liquidus, drives

CASES = (FIXED, DENS, TILT, *VARIANTS)
PRIMARY = ("H1121", "H1176", "H1360", "Cp_beil", "assay", "fusion")
PHASE = ("LiNa_liquidus", "LiK_liquidus", "NaK_liquidus")


def grades(errors):
    e = np.abs(np.asarray(errors))
    s = np.sort(e, axis=-1)[..., ::-1]
    return np.stack(
        [
            np.mean(e**2, axis=-1) ** 0.5,
            s[..., 0],
            s[..., :3].mean(axis=-1),
            (e > 1.0).sum(axis=-1),
            (e > 1.5).sum(axis=-1),
            (e > 2.0).sum(axis=-1),
        ],
        axis=-1,
    )


def full(sets):
    a = np.column_stack(list(sets.values()))
    g = grades(a)
    r = np.stack([grades(z)[..., 0] for z in sets.values()], axis=-1)
    return np.column_stack([g, r.max(axis=-1), r.mean(axis=-1)])


def reference_rows():
    groups = defaultdict(lambda: defaultdict(list))
    with (OUT / "predictions.csv").open() as f:
        for p in csv.DictReader(f):
            groups[p["model"]][p["source"]].append(p)
    return groups


def arr(rows, key="residual"):
    return np.array([float(v[key]) for v in rows])


FIELDS = "rms worst top3 above1 above1p5 above2 worst_source_rms mean_source_rms"


def central():
    groups = reference_rows()
    rows = []
    worst = []
    ranges = []
    scales = []
    unscaled = []
    for m, s in groups.items():
        for keys, tag in [(PHASE, "phases"), (PRIMARY[:3], "enthalpy")]:
            a = [(abs(float(p["residual"])), p) for k in keys for p in s[k]]
            r = np.array([v for v, p in a])
            unscaled.append(
                [
                    m,
                    tag,
                    len(r),
                    np.mean(r**2) ** 0.5,
                    *np.sort(r)[-3:][::-1],
                    np.sort(r)[-3:].mean(),
                ]
            )
        for label, keys in [
            ("enthalpy", PRIMARY[:3]),
            ("thermochemistry", PRIMARY[:4] + ("fusion",)),
            ("combined", PRIMARY),
        ]:
            p = [p for k in keys for p in s[k] if np.isfinite(float(p["scale"]))]
            e = {k: arr(s[k], "scaled") for k in keys}
            a = {k: z[np.isfinite(z)][None, :] for k, z in e.items()}
            q = full(a)[0]
            rows.append([m, label, len(p), *q])
            for i in np.argsort(-abs(arr(p, "scaled")))[:5]:
                w = p[i]
                worst.append(
                    [
                        m,
                        label,
                        w["source"],
                        w["xLi"],
                        w["Tlo"],
                        w["residual"],
                        w["scale"],
                        w["scaled"],
                    ]
                )
        for k in PRIMARY + PHASE:
            r = arr(s[k])
            ranges.append(
                [
                    m,
                    k,
                    len(r),
                    sum(r > 0),
                    sum(r < 0),
                    r.min(),
                    r.max(),
                    r.mean(),
                    abs(r.mean()) / np.sqrt(np.mean(r * r)),
                    np.sort(abs(r))[-3:].mean(),
                ]
            )
        # Explore independent changes in design weights of the 1121 and hotter experiments.
        # A common scale factor cannot change the ordering of largest errors.
        for cold in (0.75, 1.0, 1.25, 1.5):
            for hot in (0.75, 1.0, 1.25, 1.5):
                for batch in (False, True):
                    a = {}
                    for k in PRIMARY:
                        if not batch and k == "assay":
                            continue
                        w = cold if k == "H1121" else hot if k in ("H1176", "H1360") else 1.0
                        r = arr(s[k], "scaled") / w
                        a[k] = r[np.isfinite(r)][None, :]
                    scales.append([m, cold, hot, int(batch), *full(a)[0]])
    save("balanced", "model panel n " + FIELDS, rows)
    save("top_cases", "model panel source xLi T residual scale scaled", worst)
    save(
        "systematics",
        "model source n positive negative low high bias abs_bias_over_rms top3",
        ranges,
    )
    save("stress_scales", "model cold hot with_assay " + FIELDS, scales)
    save("native_tail", "model source n rms largest second third top3", unscaled)


def root3(params, m):
    # Solve the simultaneous equilibrium equations in composition and T.
    # All 441 cases retain the original central lambda without reanchoring.
    y = np.broadcast_to([0.465, 0.115, 732.9], (len(params[0]), 3)).copy()

    def residual(q):
        x = np.column_stack([q[:, :2], 1 - q[:, :2].sum(axis=1)])
        return drives(x, q[:, 2], tuple(v[:, 0] for v in params), m)

    for _ in range(8):
        v = residual(y)
        if np.max(abs(v)) < 1e-10:
            break
        eps = np.array([1e-6, 1e-6, 0.001])
        jac = np.stack([(residual(y + h) - v) / s for s, h in zip(eps, np.diag(eps))], axis=-1)
        y -= np.linalg.solve(jac, v[..., None])[..., 0]
    else:
        raise ArithmeticError("Eutectic solve failed")
    x = np.column_stack([y[:, :2], 1 - y[:, :2].sum(axis=1)])
    t = y[:, 2]
    u = np.exp(-18895 / (8.314462618 * t))
    v = (1 - u) * np.exp(-24770 / (8.314462618 * t))
    k = x[:, 2] / (1 - v)
    n = (x[:, 1] - k * v) / (1 - u)
    assert min(k.min(), n.min(), (1 - k - n).min()) > 0
    temp = t[:, None]
    hf = (
        [14518.0, 10847.0, 13763.0]
        - temp * temp * [0.008709, 0.004950, 0.007211]
        + temp * [21.494, 23.978, 20.962]
        - 2 * np.array([265000.0, 107000.0, 0]) / temp
    )
    h = value(x, t, tuple(q[:, 0] for q in params), m)[0]
    return t, (x * hf).sum(axis=1) + h - k * v * 24770 - n * u * 18895


def evaluate(m, params):
    groups = {}
    raw = []
    for name, (x, t, y, b) in observations().items():
        if name == "liquidus":
            continue
        r = value(edge(x, LK), t[0], params, m)[0] - y
        ok = np.isfinite(b)
        groups[name] = r[:, ok] / b[ok]
        raw.append(r)
    x, y = markers()[1]
    inp = np.vstack([edge(x, LK), ASSAY, NOMINAL])
    line = liquidus(inp, params, m)
    phase = line[:, : len(x)] - y
    batch = line[:, len(x)]
    t, h = root3(params, m)
    cp = []
    for f, lo, hi, c, b in [
        (0.75, 1158.0, 1344.0, 69.1, 4.6),
        (0.5, 884.0, 1083.0, 77.1, 5.8),
        (0.25, 1157.0, 1330.0, 75.0, 5.5),
    ]:
        z = edge(f, LK)
        e = (value(z, hi, params, m)[0] - value(z, lo, params, m)[0]) / (hi - lo)
        cp.append((e + z @ PURE_CP - c) / b)
    groups["Cp_beil"] = np.column_stack(cp)
    groups["assay"] = ((batch - 749.05) / 2.1)[:, None]
    groups["fusion"] = ((h - 18180.0) / 630.0)[:, None]
    all_g = full(groups)
    heat_g = full({k: groups[k] for k in PRIMARY[:3]})
    phase_g = grades(phase)[:, :3]
    raw_g = grades(np.column_stack(raw))[:, :3]
    by_source = np.column_stack([grades(v)[:, 1] for v in groups.values()])
    return np.column_stack([all_g, heat_g, phase_g, raw_g, by_source, t, h, batch])


def run():
    central()
    ids, params = scenarios()
    rows = []
    summaries = []
    quantiles = []
    for m in CASES:
        vals = evaluate(m, params)
        if m == FIXED:
            base = vals
        rows.extend([[m.name, *idx, *r] for idx, r in zip(ids, vals)])
        for col, series in [(0, "combined"), (8, "enthalpy")]:
            y = vals[:, col : col + 8]
            b = base[:, col : col + 8]
            compare = y < b - 1e-8
            summaries.append(
                [
                    m.name,
                    series,
                    len(ids),
                    *compare[:, [0, 1, 2, 6, 7]].sum(axis=0),
                    sum(compare[:, :3].all(axis=1)),
                    sum(y[:, 1] <= 2),
                    sum(y[:, 4] <= 1),
                    sum(y[:, 5] >= 2),
                    sum(y[:, 6] <= 1.0),
                ]
            )
        for k, label in [
            (0, "combined_rms"),
            (1, "combined_worst"),
            (2, "combined_top3"),
            (6, "worst_source"),
            (7, "mean_source"),
            (9, "H_worst"),
            (10, "H_top3"),
            (16, "phase_rms"),
            (17, "phase_worst"),
            (19, "raw_rms"),
            (20, "raw_worst"),
            (23, "H1176"),
            (26, "assay"),
            (27, "fusion"),
            (28, "eutectic"),
        ]:
            quantiles.append(
                [m.name, label, vals[220, k], *np.quantile(vals[:, k], [0, 0.1, 0.5, 0.9, 1])]
            )
    save(
        "grid_balance",
        "model i j "
        + FIELDS
        + " "
        + " ".join("H_" + k for k in FIELDS.split())
        + " phase_rms phase_worst phase_top3 raw_rms raw_worst raw_top3 "
        + " ".join("max_" + k for k in PRIMARY)
        + " eutectic_T fusion_H batch_T",
        rows,
    )
    save(
        "grid_wins",
        "model panel n rms_win worst_win top3_win worst_source_win mean_source_win first_three_win none_over2 at_most_one_over1p5 at_least_two_over2 all_source_rms_le1",
        summaries,
    )
    save("grid_quantiles", "model score central low p10 median p90 high", quantiles)


if __name__ == "__main__":
    run()

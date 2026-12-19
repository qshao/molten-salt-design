"""Compare the thermal hypotheses at unchanged inherited coefficients."""

import numpy as np
from phase import (
    NOMINAL,
    MASS,
    ASSAY,
    EDGE,
    BINARIES,
    read,
    edge,
    markers,
    liquidus,
    binary_root,
    ternary_root,
    heat_fusion,
    PRIOR,
)
from probe import HERE, observations
from model import state
from population import CASES, PURE_CP
from intervals import save
from environment import VARIANTS

LK = (0, 2)
LI_DP = np.genfromtxt(HERE / "inputs/li2025.csv", delimiter=",", skip_header=1)
LI_H = np.genfromtxt(HERE / "inputs/li2025_h.csv", delimiter=",", skip_header=1)
DROPS = np.array(
    [
        [884.5, 55401.02, 1755.62],
        [909.2, 60203.97, 3272.61],
        [934.1, 61230.67, 3257.18],
        [959.0, 62609.14, 4320.06],
        [983.9, 64637.25, 4438.66],
        [1008.8, 63934.57, 3770.73],
        [1033.6, 70087.33, 6002.85],
        [1058.5, 70369.88, 4353.86],
        [1083.2, 71022.81, 2463.05],
    ]
)


def secant(x, lo, hi, model):
    return (state(x, hi, model, extrapolate=True).h - state(x, lo, model, extrapolate=True).h) / (
        hi - lo
    )


def metrics(error, bar):
    valid = np.isfinite(bar)
    z = error[valid] / bar[valid]
    basic = [len(error), np.sqrt(np.mean(error**2)), max(abs(error)), np.mean(error)]
    return basic + (
        [len(z), sum(abs(z) <= 1), np.sqrt(np.mean(z * z)), max(abs(z))]
        if len(z)
        else [0, "", "", ""]
    )


def direct(model):
    t, h, b = DROPS.T
    w = b**-2
    u = t - np.average(t, weights=w)
    coef = w * u / sum(w * u**2)
    mu = h @ coef
    se = np.sqrt(
        sum(w * (h - np.average(h, weights=w) - mu * u) ** 2) / (len(w) - 2) / sum(w * u**2)
    )
    x = edge(0.5, LK)
    pred = coef @ np.array([state(x, f, model).h for f in t]) + x @ PURE_CP
    return mu, se, pred


def dp_rows():
    raw = dict(zip(LI_H[:, 0], LI_H[:, 1:]))
    rows = []
    for t, lo, hi, p, q, r, v in LI_DP:
        quotient = (raw[hi] - raw[lo]) / (hi - lo)
        runs = np.array([p, q, r])
        if not (abs(runs.mean() - v) < 0.00051 and np.all(quotient > 0)):
            raise ArithmeticError(t)
        rows.append([t, lo, hi, *runs, v, runs.std(ddof=1), *list(quotient / runs)])
    save("li2025_check", "T lo hi run1 run2 run3 published_mean run_sd ratio1 ratio2 ratio3", rows)


def points(m):
    for label, pair, (x, y) in zip(EDGE, BINARIES, markers()):
        for a, u in zip(x, y):
            p = edge(a, pair)
            yield label + "_liquidus", "K", *p, u, u, u, np.nan, liquidus(p, m)
    for k, (x, t, y, b) in observations().items():
        if k == "liquidus":
            continue
        for p, f, u, s in zip(edge(x, LK), t, y, b):
            yield k, "J_mol", *p, f, f, u, s, state(p, f, m).h
    for f, a, b, c, y in read(
        "database_comparison", "case", "pair", "group pctLi pctNa pctK calculation_K"
    ).T:
        p = np.array([a, b, c]) / 100
        yield "database", "K", *p, y, y, y, np.nan, liquidus(p, m)
    yield "assay", "K", *ASSAY, 749.05, 749.05, 749.05, 2.1, liquidus(ASSAY, m)
    z, t = ternary_root(m)
    yield "fusion", "J_mol", *z, t, t, 18180.0, 630.0, heat_fusion(z, t, m)
    for j, a, lower_edge, h, y, b in np.genfromtxt(
        PRIOR / "inputs/intervals.csv", delimiter=",", skip_header=1
    ):
        if j != 2:
            continue
        x = edge(a, LK)
        yield (
            "Cp_beil",
            "J_mol_K",
            *x,
            lower_edge,
            h,
            y,
            b,
            x @ PURE_CP + secant(x, lower_edge, h, m),
        )
    for name, j, lower_edge, h, y, b in (
        ("LiK", 2, 884.0, 1083.0, 7.6575, 1.0775),
        ("LiNa", 1, 1230.0, 1470.0, 2.085, 0.3175),
    ):
        x = edge(0.5, (0, j))
        yield name + "_Cp_excess", "J_mol_K", *x, lower_edge, h, y, b, secant(x, lower_edge, h, m)
    yield "Cp_weighted", "J_mol_K", *edge(0.5, LK), 884.5, 1083.2, *direct(m)
    for t, y in zip(np.arange(500, 701, 50) + 273.15, [1.63, 1.64, 1.65, 1.64, 1.66]):
        cp = (state(NOMINAL, t, m).cp + NOMINAL @ PURE_CP) / (NOMINAL @ MASS)
        yield "Cp_ANL", "J_g_K", *NOMINAL, t, t, y, np.nan, cp
    for t, lo, hi, _, _, _, y in LI_DP:
        cp = (secant(NOMINAL, lo, hi, m) + NOMINAL @ PURE_CP) / (NOMINAL @ MASS)
        yield "Cp_simulation", "J_g_K", *NOMINAL, lo, hi, y, np.nan, cp


def run():
    dp_rows()
    allpts = []
    summary = []
    states = []
    eut = []
    for model in (*CASES, *VARIANTS):
        m = model.name
        groups = {}
        for row in points(model):
            k, units, *_, y, b, pred = row
            e = pred - y
            allpts.append([m, *row, e, e / b])
            groups.setdefault((k, units), []).append([e, b])
        for label, keys, unit in [
            ("H_all", ("H1121", "H1176", "H1360"), "J_mol"),
            ("binary_all", tuple(q + "_liquidus" for q in EDGE), "K"),
        ]:
            groups[label, unit] = sum((groups[k, unit] for k in keys), [])
        for (k, unit), r in groups.items():
            summary.append([m, k, unit, *metrics(*np.array(r).T)])
        x, t = ternary_root(model)
        states.append([m, *x, t, t - 732.9, liquidus(NOMINAL, model), heat_fusion(x, t, model)])
        for k, pair in zip(EDGE, BINARIES):
            a, t = binary_root(pair, model)
            eut.append([m, k, *edge(a, pair), t])
    save(
        "predictions",
        "model source unit xLi xNa xK Tlo Thi comparison scale prediction residual scaled",
        allpts,
    )
    save(
        "scores",
        "model source unit n rms worst bias scales inside scaled_rms scaled_worst",
        summary,
    )
    save("phase", "model xLi xNa xK T departure nominal_T Hfusion", states)
    save("binary_phase", "model system xLi xNa xK T", eut)


if __name__ == "__main__":
    run()

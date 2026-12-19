"""Paired sensitivity analysis and individual residuals for the cage models."""

import numpy as np
from base27 import data, LK, CENTRAL, PARAMS, CENTER, IDS, save
from cages import CASES, result
from phase import edge, markers, ASSAY
from motif_check import DB, line, invariant, heat, combined
from reevaluate import MODES, HEAD, summarize, compare, screen
from population import PURE_CP
from tail import grades
from semigrand import same_T, select, signed, energy_chords


def residual(m, mode="full", params=PARAMS):
    groups = {}
    native = []
    for t, (x, y, b) in data(mode).items():
        h = result(edge(x, LK), float(t), m, params)[0]
        ok = np.isfinite(b)
        groups[f"H{t}"] = (h[..., ok] - y[ok]) / b[ok]
        native.append(h - y)
    cp = []
    for a, lo, hi, y, b in [
        (0.75, 1158.0, 1344.0, 69.1, 4.6),
        (0.5, 884.0, 1083.0, 77.1, 5.8),
        (0.25, 1157.0, 1330.0, 75.0, 5.5),
    ]:
        p = edge(a, LK)
        sec = (result(p, hi, m, params)[0] - result(p, lo, m, params)[0]) / (hi - lo)
        cp.append((sec + p @ PURE_CP - y) / b)
    groups["Cp_beil"] = np.column_stack(cp)
    return groups, np.concatenate(native, axis=-1)


def predict(m, kind):
    x, t, h = invariant(kind, model=m)
    ass = line(ASSAY, kind, model=m)
    return x, t, h, ass


def external(m, kind):
    for t in [1100, 1200, 1300]:
        for sample, stable in [("all", False), ("stable", True)]:
            z, x = select(t, stable=stable)
            d = same_T(z, x, t, (m, kind))
            idx = d["far"]
            v = (d["diff"][idx] - d["bet"][idx]) / d["norm"][idx]
            c = energy_chords(z, x, d)
            _, use, h0, h, c0, cp, _ = c
            yield [
                m.name,
                kind,
                t,
                sample,
                len(x),
                sum(idx),
                *signed(v)[1::2],
                *signed(d["pair"])[1::2],
                *signed(d["xx"] - d["ref"])[1::2],
                *signed((h - h0)[use])[1::2],
                *signed((cp - c0)[use])[1::2],
            ]


def main():
    raw = []
    table = []
    detail = []
    panels = []
    stress = []
    others = []
    transfer = []
    by_point = []
    xx, yy = markers()[1]
    for m in CASES:
        key = m.name
        z, t, h, b = predict(m, "flat")
        ph = line(edge(xx, LK), "flat", PARAMS, m) - yy
        g, v = residual(m)
        y = combined(g, b, h)
        native = grades(v)
        phase = grades(ph)
        if key == "fixed":
            ref = y
        if key == "add":
            base = y
        table.append(
            [
                key,
                *summarize(y),
                *native[CENTER, :3],
                native[:, 1].max(),
                *phase[CENTER, :3],
                phase[:, 1].max(),
                *compare(y, ref),
            ]
        )
        if key != "fixed":
            stress.append(
                [
                    key,
                    *compare(y, base),
                    sum(screen(y) & ~screen(base)),
                    sum(~screen(y) & screen(base)),
                    *np.max(y - base, axis=0)[[0, 1, 2, 6]],
                ]
            )
        for mode in MODES:
            u, vals = (g, v) if mode == "full" else residual(m, mode)
            panel = combined(u, b, h)
            panels.append([key, mode, *summarize(panel)])
        groups = dict(
            **g,
            assay=((b - 749.05) / 2.1)[:, None],
            fusion=((h - 18180) / 630.0)[:, None],
        )
        for name, vs in groups.items():
            r = grades(vs)
            for i, u in enumerate(vs.T):
                by_point.append(
                    [
                        key,
                        name,
                        i + 1,
                        u[CENTER],
                        min(u),
                        max(u),
                        *(sum(abs(u) > scale) for scale in [1, 1.5, 2]),
                    ]
                )
        for i, idx in enumerate(IDS):
            detail.append(
                [
                    key,
                    *idx,
                    *y[i],
                    *native[i, :2],
                    *phase[i, :2],
                    b[i],
                    t[i],
                    h[i],
                    *z[i],
                ]
            )
        for r, a in enumerate(v.T):
            raw.append([key, r + 1, a[CENTER], min(a), max(a)])
        for kind in (
            ("flat", "triangle", "ring", "off")
            if key
            in (
                "fixed",
                "add",
                "pair",
                "ind_pair",
                "trace",
                "dipole",
                "ind_trace",
                "ind_dipole",
            )
            else ("flat",)
        ):
            z1, t1, h1, b1 = (z, t, h, b) if kind == "flat" else predict(m, kind)
            scores = combined(g, b1, h1)
            db = line(DB[:, 1:4] / 100.0, kind, CENTRAL, m) - DB[:, -1]
            a, c, d, e = heat(kind, m)
            others.append(
                [
                    key,
                    kind,
                    *summarize(scores),
                    b1[CENTER],
                    t1[CENTER],
                    h1[CENTER],
                    *signed(db)[1::2],
                    *signed(a - c)[1::2],
                    *signed(d - e)[1::2],
                ]
            )
            if key in (
                "fixed",
                "add",
                "pair",
                "ind_pair",
                "trace",
                "dipole",
                "ind_trace",
                "ind_dipole",
            ):
                transfer.extend(external(m, kind))
    wins = "win_rms win_max win_top3 win_group win_three win_four"
    save(
        "cages",
        "gate "
        + HEAD
        + " J_rms J_max J_top3 J_grid_max K_rms K_max K_top3 K_grid_max "
        + wins,
        table,
    )
    save(
        "cages_detail",
        "gate i j rms max top3 above1 above1p5 above2 group_max group_mean J_rms J_max K_rms K_max assay_T eut_T H Li Na K",
        detail,
    )
    save(
        "cages_against_add",
        "gate "
        + wins
        + " new_pass lost_pass largest_RMS_rise largest_max_rise largest_top3_rise largest_group_rise",
        stress,
    )
    save("cages_raw", "gate index central min max", raw)
    save(
        "cages_points",
        "gate group order central min max above1 above1p5 above2",
        by_point,
    )
    save("cages_sensitivity", "gate mode " + HEAD, panels)
    save(
        "cages_ter",
        "gate motif "
        + HEAD
        + " assay_T eut_T H db_rms db_max cal_rms cal_max anl_rms anl_max",
        others,
    )
    save(
        "cages_sim",
        "gate motif T sample states pairs rms max mu_rms mu_max xx_rms xx_max H_rms H_max C_rms C_max",
        transfer,
    )


if __name__ == "__main__":
    main()

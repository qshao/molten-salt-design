"""Matched comparison of earlier models on the recovered error bars.
Rerun the 25 enthalpies for each scenario and central means with every
choice of width. Preserve the original thermal scenarios and phase evidence.
"""

from collections import defaultdict
import numpy as np
from base27 import CENTER, IDS, PARAMS, LK, GROUPS, PARENT, data, read, save
from tail import grades, full, CASES as JOINT
from phase import edge
from population import CASES as COUNT, FIXED
from environment import VARIANTS, ANCHOR, ANCHOR_ADD, STATIC_ANCHOR
from scenario import binary
from evaluate import value
from model import state

ALL = (*COUNT, *VARIANTS)
MODES = ("old", "visible", "just_widths", "full", "rounded", "vector")
METRICS = "rms max top3 above1 above1p5 above2 group_max group_mean".split()
SELECT = (FIXED, ANCHOR, ANCHOR_ADD, STATIC_ANCHOR)


def prior():
    aux = defaultdict(lambda: defaultdict(list))
    for r in read("predictions", PARENT / "results"):
        if r["source"] in (*GROUPS[3:], "LiK_liquidus"):
            aux[r["model"]][r["source"]].append(
                float(r["residual" if "liquidus" in r["source"] else "scaled"])
            )
    grid = defaultdict(list)
    for r in read("grid_balance", PARENT / "results"):
        grid[r["model"]].append(r)
    return aux, grid


def errors(model, mode="full", at=PARAMS):
    raw, groups = {}, {}
    for t, (x, y, b) in data(mode).items():
        if model in JOINT:
            h = value(edge(x, LK), float(t), at, model)[0]
        else:
            h = binary(x, float(t), model, at)[0]
        res = h - y
        key = f"H{t}"
        raw[key] = res
        ok = np.isfinite(b)
        groups[key] = res[:, ok] / b[ok]
    return raw, groups


def screen(v):
    return (v[:, 6] <= 1.0) & (v[:, 4] <= 1) & (v[:, 5] == 0)


def summarize(v):
    return [
        *v[CENTER],
        v[:, 0].max(),
        v[:, 1].max(),
        v[:, 2].max(),
        v[:, 6].max(),
        *(int(np.sum(v[:, j] >= 2)) for j in (3, 4, 5)),
        int(np.sum(v[:, 5] >= 1)),
        int(v[:, 4].max()),
        int((v[:, 1] <= 1.5).sum()),
        int(screen(v).sum()),
    ]


TAIL = "grid_rms grid_max grid_top3 grid_group_max multiple1 multiple1p5 multiple2 any2 largest_count1p5 all1p5 pass"
HEAD = " ".join(METRICS) + " " + TAIL


def compare(v, base):
    good = v < base - 1.0e-7
    return [
        *(good[:, i].sum() for i in (0, 1, 2, 6)),
        good[:, :3].all(axis=1).sum(),
        (good[:, :3].all(axis=1) & good[:, 6]).sum(),
    ]


def run():
    aux, archive = prior()
    reference = {}
    central = []
    grid = []
    by_source = []
    detail = []
    comparison = []
    attribution = []
    for m in ALL:
        key = m.name
        other = aux[key]
        # Recalculate all Cp deviations for the noncentral panel comparisons.
        if m in JOINT:
            from population import PURE_CP

            extra = []
            for a, lo, hi, c, b in [
                (0.75, 1158.0, 1344.0, 69.1, 4.6),
                (0.5, 884.0, 1083.0, 77.1, 5.8),
                (0.25, 1157.0, 1330.0, 75.0, 5.5),
            ]:
                z = edge(a, LK)
                sec = (value(z, hi, PARAMS, m)[0] - value(z, lo, PARAMS, m)[0]) / (
                    hi - lo
                )
                extra.append((sec + z @ PURE_CP - c) / b)
            ar = archive[key]
            assert [(r["i"], r["j"]) for r in ar] == IDS
            batch = np.array([float(r["batch_T"]) for r in ar])
            fusion = np.array([float(r["fusion_H"]) for r in ar])
            rest = dict(
                Cp_beil=np.column_stack(extra),
                assay=((batch - 749.05) / 2.1)[:, None],
                fusion=((fusion - 18180) / 630.0)[:, None],
            )
            for group, q in rest.items():
                np.testing.assert_allclose(q[CENTER], other[group], atol=1.0e-6)
        for mode in MODES:
            raw, g = errors(m, mode)
            enthalpy = full(g)
            native = grades(np.column_stack(list(raw.values())))
            nominal = {
                **{k: z[CENTER : CENTER + 1] for k, z in g.items()},
                **{k: np.atleast_2d(other[k]) for k in GROUPS[3:]},
            }
            score = full(nominal)[0]
            phase = grades(other["LiK_liquidus"])[:3]
            central.append(
                [
                    key,
                    mode,
                    sum(z.shape[1] for z in g.values()),
                    *enthalpy[CENTER],
                    *score,
                    *native[CENTER, :3],
                    *phase,
                ]
            )
            panels = {"H": enthalpy}
            if m in JOINT:
                panels["combined"] = full({**g, **rest})
                np.testing.assert_allclose(
                    panels["combined"][CENTER], score, atol=2.0e-8
                )
                if mode == "old":
                    z = np.array(
                        [
                            [
                                float(r[k])
                                for k in [
                                    "rms",
                                    "worst",
                                    "top3",
                                    "above1",
                                    "above1p5",
                                    "above2",
                                    "worst_source_rms",
                                    "mean_source_rms",
                                ]
                            ]
                            for r in ar
                        ]
                    )
                    np.testing.assert_allclose(panels["combined"], z, atol=2.0e-7)
            for panel, v in panels.items():
                if m == FIXED:
                    reference[mode, panel] = v
                comparison.append(
                    [
                        key,
                        mode,
                        panel,
                        *summarize(v),
                        *compare(v, reference[mode, panel]),
                    ]
                )
                if mode in ("old", "full") and m in SELECT:
                    grid.extend(
                        [[key, mode, panel, *pair, *vec] for pair, vec in zip(IDS, v)]
                    )
            if mode == "full":
                for t, (x, y, b) in data().items():
                    k = f"H{t}"
                    r = raw[k]
                    z = g[k]
                    calc = state(edge(x, LK), float(t), m).h
                    np.testing.assert_allclose(calc - y, r[CENTER], atol=1.0e-6)
                    q = grades(z)
                    by_source.append(
                        [
                            key,
                            k,
                            len(x),
                            *q[CENTER],
                            *grades(r[CENTER])[:3],
                            np.max(q[:, 1]),
                            (q[:, 1] <= 1).sum(),
                        ]
                    )
                    for i in range(len(x)):
                        detail.append(
                            [
                                key,
                                t,
                                i + 1,
                                x[i],
                                y[i],
                                b[i],
                                calc[i],
                                r[CENTER, i],
                                z[CENTER, i],
                                z[:, i].min(),
                                z[:, i].max(),
                                *(np.sum(abs(z[:, i]) > a) for a in (1, 1.5, 2)),
                            ]
                        )
                for i, idx in enumerate(IDS):
                    normalized = np.column_stack(list(g.values()))[i]
                    attribution.append(
                        [
                            key,
                            *idx,
                            normalized[8],
                            normalized[9],
                            normalized[15],
                            normalized[16],
                            np.argmax(abs(normalized)) + 1,
                        ]
                    )
    save(
        "prior_scores",
        "model readings nH "
        + " ".join("H_" + k for k in METRICS)
        + " "
        + " ".join(METRICS)
        + " J_rms J_max J_top3 K_rms K_max K_top3",
        central,
    )
    save(
        "prior_sensitivity",
        "model readings panel "
        + HEAD
        + " win_rms win_max win_top3 win_group win_three win_four",
        comparison,
    )
    save(
        "series",
        "model source n rms max top3 above1 above1p5 above2 J_rms J_max J_top3 grid_max grid_all_inside",
        by_source,
    )
    save(
        "prior_residuals",
        "model T order x H width predicted residual scaled grid_low grid_high above1 above1p5 above2",
        detail,
    )
    save("prior_grid", "model readings panel i j " + " ".join(METRICS), grid)
    save(
        "prior_extremes", "model i j KF1121 Li1176 KF1176 Li1360 argmax_H", attribution
    )


if __name__ == "__main__":
    run()

"""System-level strict tests, empirical tolerances and sensitivity in descriptor space."""

import multiprocessing as mp
import os
import numpy as np
from stress36 import design
from combine36 import Combo, NEIGHBORS, VOLS, MASKS
from volume36 import shift, base, tangent, params, access
from ladder35 import R, save, read
from rubidium36 import drives, polar, state_args, mixed
from compatible36 import matrices, potential
from neighbor36 import change, coeff
from audit36 import LAWS, DATA, KEY, WIDTH, TAG
from ten36 import VALID
from cluster_checks36 import M
from scipy.optimize import brentq
from arrests36 import upper, TESTS
from dataclasses import replace
from volume_stress36 import GRID

NAMES = ["C1", "V1", "V12", "JC1", "JV1", "JV12"]
ACTIVE = np.flatnonzero(VALID)
SYSTEMS = sorted(set(KEY[ACTIVE]))
MEASURE = (
    np.isin(TAG, ["kang_heat", "kang_cool", "quad"])
    | MASKS["Dixon_heat"]
    | (np.arange(len(DATA)) == 13)
)


def probe(z):
    _, j, v = z
    r = tuple(v)
    par = replace(LAWS["C1"], shift=r)
    raw = np.full((len(NAMES), len(DATA)), np.nan)
    for i in ACTIVE:
        q = DATA[i]
        x = np.array(q.x)
        s, a = q.s, q.a
        du = potential(par, s, a, x)[0]
        odd = change(NEIGHBORS["J"], s, a, x, r)[0]
        for ix, w in enumerate(VOLS.values()):
            if not M[i] and ix:
                raw[ix, i] = raw[0, i]
                raw[ix + 3, i] = raw[3, i]
                continue
            dv = shift(w, s, a, x, r)[0]
            for b in [0, 1]:
                ent = dv + b * odd

                def f(t):
                    mu = mixed(s, a, x, t, "S", r, full=False)[0] + du + R * t * ent
                    return max(drives(s, a, mu, t).values())

                raw[ix + b * 3, i] = brentq(f, 260.0, 1550.0, xtol=1.0e-7) - q.t
    low = np.full(len(NAMES), np.inf)
    for s, a, x, t in GRID:
        D = tangent(x)
        g = base(s, a, x, t, r)
        h = change(NEIGHBORS["J"], s, a, x, r)[2]
        for ix, w in enumerate(VOLS.values()):
            q = g + shift(w, s, a, x, r)[2]
            for b in [0, 1]:
                k = ix + 3 * b
                low[k] = min(low[k], 1 + np.linalg.eigvalsh(D.T @ (q + b * h) @ D)[0])
    for f in [params, access, polar, state_args, coeff, matrices]:
        f.cache_clear()
    return j, low, raw[:, ACTIVE]


def metrics(e, key, width):
    levels, idx, counts = np.unique(key, return_inverse=True, return_counts=True)
    assert np.isfinite(e).all()
    m = np.isfinite(width)
    return [
        len(key),
        len(levels),
        np.sqrt((e**2 / (counts[idx] * len(levels))).sum()),
        np.sqrt((e**2).mean()),
        abs(e).max(),
        (abs(e) < 10).sum(),
        sum(np.all(abs(e[key == k]) < 10) for k in levels),
        m.sum(),
        np.sum(abs(e[m]) <= width[m]),
        (abs(e) - np.nan_to_num(width)).max()
        if not m.all()
        else max(0.0, (abs(e) - width).max()),
        np.sum((abs(e) - np.nan_to_num(width)) < 10),
    ]


def summary():
    points = {}
    for r in read("final_points"):
        if r["primary"] == "1":
            points.setdefault(r["law"], {})[int(r["id"])] = float(r["error"])
    for r in read("combo_points"):
        if VALID[int(r["id"])]:
            points.setdefault(r["law"], {})[int(r["id"])] = float(r["error"])
    grid = []
    scores = []
    dixon = [
        q for q in read("arrest_dixon") if q["law"] == "C1" and not q["default_id"]
    ]

    def law(k):
        if k in TESTS:
            return TESTS[k]
        if k in ["C3", "Cinf", "S"]:
            return LAWS[k]
        if k == "35":
            return lambda s, a, x, t: mixed(s, a, x, t, "35", full=False)[0]
        return Combo(k[0], k[1:])

    for key, d in points.items():
        m = law(key)
        e = np.array([d.get(i, np.nan) for i in range(len(DATA))])
        ext = np.array(
            [
                upper(m, q["s"], q["a"], np.array(q["x"].split("/"), float))[0]
                - float(q["T"])
                for q in dixon
            ]
        )
        extra = np.array([q["s"] + q["a"] for q in dixon])
        width = np.array([float(q["width"]) for q in dixon])
        for z in SYSTEMS:
            subset = (KEY == z) & VALID
            ids = np.flatnonzero(subset)
            j = ids[np.argmax(abs(e[subset]))]
            grid.append(
                [
                    key,
                    z,
                    DATA[j].s,
                    DATA[j].a,
                    j,
                    DATA[j].source,
                    DATA[j].tag,
                    e[j],
                    *metrics(e[subset], KEY[subset], WIDTH[subset]),
                ]
            )
        for group, subset, include in [
            ("core", VALID, False),
            ("complete_upper", VALID, True),
            ("named_liquidus", MEASURE, True),
            ("named_with_thesis", MEASURE | MASKS["thesis_clear"], True),
            ("measure_plus_INL", MEASURE | MASKS["thesis_clear"] | MASKS["INL"], True),
            ("primary_width", VALID & np.isfinite(WIDTH), False),
            (
                "explicit_width",
                (MEASURE | MASKS["thesis_clear"]) & np.isfinite(WIDTH),
                True,
            ),
            ("diagram_centers", MASKS["curve"] | MASKS["section_S5"], False),
            (
                "assigned_contacts",
                VALID
                & ~(MASKS["curve"] | MASKS["section_S5"] | MEASURE | MASKS["INL"]),
                False,
            ),
        ]:
            a, b, c = e[subset], KEY[subset], WIDTH[subset]
            if include:
                keep = (
                    np.isfinite(width)
                    if group == "explicit_width"
                    else np.ones(len(ext), bool)
                )
                a, b, c = (
                    np.r_[a, ext[keep]],
                    np.r_[b, extra[keep]],
                    np.r_[c, width[keep]],
                )
            scores.append([key, group, *metrics(a, b, c)])
    header = " n systems balanced rms peak passes passed_systems widths inside distance_peak after_width"
    save("grades", "law key s a id source tag signed" + header, grid)
    save("grades_groups", "law group" + header, scores)


def main():
    summary()
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as p:
        results = p.map(probe, [q for q in design() if q[0] == "joint"], chunksize=1)
    sample, low, values = map(np.array, zip(*results))
    assert np.array_equal(sample, np.arange(512))
    check = np.array(
        [
            float(q["error"])
            for q in read("volume_scenarios")
            if q["law"] == VOLS["V12"].key
        ]
    )
    assert np.max(abs(check - values[:, 2, M[VALID]].ravel())) < 1.0e-5
    groups = {k: KEY[VALID] == k for k in SYSTEMS}
    groups.update(
        core=VALID[VALID], binary=~M[VALID], larger=M[VALID], liquidus=MEASURE[VALID]
    )
    tab = []
    series = []
    for name, index in groups.items():
        keys = KEY[VALID][index]
        labels, ix, counts = np.unique(keys, return_inverse=True, return_counts=True)
        e = values[:, :, index]
        z = np.abs(e)
        peak = z.max(2)
        rms = np.sqrt(np.mean(z * z, 2))
        bal = np.sqrt(np.sum(z * z / counts[ix], 2) / len(labels))
        passed = (z < 10).sum(2)
        hit = np.sum([np.all(z[:, :, keys == k] < 10, 2) for k in labels], axis=0)
        for j, k in enumerate(NAMES):
            for label, v in [
                ("peak", peak),
                ("rms", rms),
                ("balanced", bal),
                ("under10", passed),
                ("systems", hit),
            ]:
                tab.append(
                    [
                        name,
                        k,
                        label,
                        len(keys),
                        len(labels),
                        len(e),
                        sum(peak[:, j] < 10),
                        *np.quantile(v[:, j], [0.0, 0.05, 0.5, 0.95, 1.0]),
                        sum(v[:, j] < v[:, 2] - 1.0e-6),
                        sum(v[:, j] > v[:, 2] + 1.0e-6),
                    ]
                )
            if name == "core":
                series.extend(
                    [
                        k,
                        i,
                        low[i, j],
                        peak[i, j],
                        rms[i, j],
                        bal[i, j],
                        passed[i, j],
                        hit[i, j],
                    ]
                    for i in sample
                )
    save(
        "grades_sensitivity",
        "group law metric n systems trials all_under10 min q05 median q95 max smaller_V12 larger_V12",
        tab,
    )
    save(
        "grades_trials", "law trial curvature peak rms balanced under10 systems", series
    )


if __name__ == "__main__":
    main()

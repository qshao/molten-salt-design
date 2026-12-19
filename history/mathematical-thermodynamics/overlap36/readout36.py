"""Diagram-reading sensitivity, distinct from laboratory temperature widths."""

import numpy as np
from scipy.optimize import brentq
from collections import defaultdict
from audit36 import boxes, DATA
from multi36 import pixels
from rubidium36 import drives
from ladder35 import read, save
from ten36 import VALID

MODELS = ["SP", "C1", "V12", "JV12", "JV1"]


def coordinates():
    for s, a, ref, u, t in boxes():
        yield (
            s,
            a,
            ref,
            np.array([[v, 1 - v] for v in u]),
            np.array(t),
            "Rb" if "R" in s else "original_Cl",
        )
    for p, s, case, event, u, lo, hi, t, tlo, thi, *w in pixels():
        if event == "upper" and case == ("S5" if s == "LNC" else "printed"):
            yield (
                s,
                "F",
                p,
                np.array(w).reshape(3, 3),
                np.array([t, tlo, thi]),
                "sections",
            )


def summary():
    point = {}
    for tab in ("final_points", "combo_points"):
        for r in read(tab):
            if r["law"] in MODELS and VALID[int(r["id"])]:
                point[r["law"], int(r["id"])] = float(r["error"])
    rows = []
    unique = set()
    for s, a, ref, xyz, temps, category in coordinates():
        ids = [
            i
            for i in np.flatnonzero(VALID)
            if DATA[i].s == s
            and DATA[i].a == a
            and DATA[i].source == ref
            and abs(DATA[i].t - temps[0]) < 1.0e-6
            and np.max(abs(xyz[0] - DATA[i].x)) < 1e-7
        ]
        assert len(ids) == 1
        i = ids[0]
        assert i not in unique
        unique.add(i)
        q = DATA[i]
        for name in MODELS:

            def predict(x):
                def f(t):
                    v = members_at(s, a, x, t, name)
                    return max(drives(s, a, v, t).values())

                return brentq(f, 400.0, 1550.0)

            root = np.array([predict(x) for x in xyz])
            residual = point[name, i]
            assert abs(root[0] - temps[0] - residual) < 1e-5
            gap = min(max(0.0, v - temps[2], temps[1] - v) for v in root)
            assert gap <= abs(residual) + 1e-5
            rows.append(
                [
                    name,
                    i,
                    category,
                    q.id,
                    ref,
                    *temps,
                    *root,
                    residual,
                    gap,
                    int(gap < 10),
                ]
            )
    assert len(unique) == 244
    save(
        "readout_points",
        "law id group key source T low high nominal left right error gap within10",
        rows,
    )
    stats = []
    for name in MODELS:
        selected = defaultdict(list)
        for law, i, group, _, _, t, low, hi, calc, left, right, error, gap, ok in rows:
            if law != name:
                continue
            for k in [group, "graphs"]:
                selected[k].append([i, error, gap])
        for i in np.flatnonzero(VALID):
            err = point[name, i]
            q = DATA[i]
            gap = abs(err)
            if np.isfinite(q.width):
                assert i not in unique
                gap = max(0.0, gap - q.width)
            elif i in unique:
                gap = next(v[-1] for v in selected["graphs"] if v[0] == i)
            selected["all"].append([i, err, gap])
        for k, vals in selected.items():
            ids, e, g = np.array(vals).T
            stats.append(
                [
                    name,
                    k,
                    len(e),
                    np.sqrt(np.mean(e**2)),
                    max(abs(e)),
                    sum(abs(e) < 10),
                    np.sqrt(np.mean(g**2)),
                    max(g),
                    sum(g < 10),
                    int(ids[np.argmax(g)]),
                    sum(g <= 1e-6),
                ]
            )
    save(
        "readout_groups",
        "law group n rms peak pass gap_rms gap_peak gap_pass worst_id zero_gap",
        stats,
    )


def members_at(s, a, x, t, name):
    from rubidium36 import mixed
    from combine36 import Combo

    if name == "SP":
        return mixed(s, a, x, t, name, full=False)[0]
    return Combo("J" if name.startswith("J") else "", name.removeprefix("J"))(
        s, a, x, t
    )


def rb_feed():
    from coexist36 import solve, muSP
    from combine36 import Combo
    from arrests36 import upper

    records = []
    for name in MODELS:
        law = (
            muSP
            if name == "SP"
            else Combo("J" if name.startswith("J") else "", name.removeprefix("J"))
        )
        for i in [515, 516, 518, 522]:
            q = DATA[i]
            assert q.s == "LNR" and q.a == "F"
            x = np.array(q.x)
            t, phase = upper(law, q.s, q.a, x)
            for solids in ["LN R LR", "L LN LR"]:
                r = solve(law, i, solids, x0=np.array([0.42, 0.09, 0.49]))
                assert r[0] == "ok"
                w = np.array(list(map(float, r[10].split("/"))))
                b = np.array(list(map(float, r[11].split("/"))))
                fraction = (
                    min(b / w, default=0.0) if min(w) > 0 and min(b) > 0 else np.nan
                )
                if np.isfinite(fraction):
                    assert min(b - fraction * w) > -1.0e-8 and fraction <= 1 + 1.0e-9
                records.append(
                    [
                        name,
                        i,
                        q.source,
                        "/".join(map(str, x)),
                        q.t,
                        t,
                        t - q.t,
                        phase,
                        solids,
                        *r,
                        fraction,
                    ]
                )
    save(
        "readout_arrests",
        "law id source feed T upper error first solids status kind tie tie_error dx lever feed_lever other minimum_probe x amounts feed_amounts compositions max_tie_liquid",
        records,
    )


if __name__ == "__main__":
    rb_feed()
    summary()

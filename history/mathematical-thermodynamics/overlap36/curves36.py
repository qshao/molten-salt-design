"""Unselected phase markers and the attractive-only exclusion."""

from collections import defaultdict
import numpy as np
from ladder35 import R, read, save, PHASES
from liquid36 import Law
from search36 import finalists, leaf
from solids36 import phase, point, metrics


def chloride():
    axes = {q["s"]: q for q in read("chloride_graph", "inputs")}
    for q in read("chloride_symbols", "inputs"):
        s = q["s"]
        r = axes[s]
        left, right, top, bottom, thi, tlo = map(
            float, [r[k] for k in ("left", "right", "top", "bottom", "Ttop", "Tbottom")]
        )
        x = (float(q["px"]) - left) / (right - left)
        if r["axis"] != s[0]:
            x = 1 - x
        y = thi + 273.15 + (tlo - thi) * (float(q["py"]) - top) / (bottom - top)
        yield s, q["ref"], x, y, 3 / (right - left), 3 * (thi - tlo) / (bottom - top)


def marker_data():
    for q in read("fluoride_phase", "inputs"):
        yield q["sys"], "F", q["group"], float(q["a"]), float(q["T"])
    for s, g, x, t, _, __ in chloride():
        yield s, "Cl", g, x, t


def limit():
    out = []
    results = defaultdict(list)
    for j, (s, a, g, u, t) in enumerate(marker_data()):
        x = np.array([u, 1 - u])
        mu = R * t * np.log(x)
        gap, solid, f = phase(s, a, t, mu)
        ideal = point(s, a, x, "ideal")[0]
        debt = max(-gap, 0.0)
        out.append([j, s, a, g, u, t, ideal, t - ideal, gap, solid, f, debt])
        results[s, a].append([t - ideal, debt])
    save(
        "attraction_limits",
        "id system anion source x_first T upper_T lower_miss drive solid y required_mu",
        out,
    )
    tab = []
    for (s, a), arr in results.items():
        dt, w = np.array(arr).T
        tab.append(
            [
                s,
                a,
                len(dt),
                (dt > 0).sum(),
                (dt > 20).sum(),
                (dt > 40).sum(),
                *metrics(np.maximum(dt, 0)),
                w.max(),
            ]
        )
    save(
        "attraction_summary",
        "system anion n positive over20 over40 floor_rms floor_max required_mu",
        tab,
    )


def history(laws):
    vals = list(chloride())
    save("chloride_inputs", "system ref x_first T dx3 dt3", vals)
    details = []
    scores = []
    summ = []
    for law in ["SP", *laws]:
        key = law if isinstance(law, str) else law.key
        subs = defaultdict(list)
        for i, (s, g, u, t, dx, dt) in enumerate(vals):
            expr = leaf(s, "Cl", law)
            t0, solid, f = point(s, "Cl", np.array([u, 1 - u]), expr)
            tm, tp = [
                point(s, "Cl", np.array([y, 1 - y]), expr)[0] for y in (u - dx, u + dx)
            ]
            lo = min(t0, tm, tp)
            hi = max(t0, tm, tp)
            rem = max(lo - (t + dt), t - dt - hi, 0.0)
            details.append([key, i, s, g, u, t, t0, t0 - t, solid, f, tm, tp, rem])
            subs[s].append([t0 - t, rem])
        rms = []
        for s, z in subs.items():
            e, rem = np.array(z).T
            scores.append([key, s, len(e), *metrics(e), np.mean(e), *metrics(rem)])
            rms.append(metrics(e)[0])
        all_errors = np.vstack(list(subs.values()))
        summ.append(
            [
                key,
                len(all_errors),
                *metrics(all_errors[:, 0]),
                *metrics(all_errors[:, 1]),
                np.mean(rms),
                max(rms),
            ]
        )
    save(
        "chloride_points",
        "law index system source x_first obs calc error solid y calc_minus3 calc_plus3 residual3",
        details,
    )
    save("chloride_systems", "law system n rms peak bias rms3 peak3", scores)
    save(
        "chloride_scores",
        "law n rms peak rms3 peak3 mean_system_rms worst_system_rms",
        summ,
    )


def observation(model):
    out = []
    for s, a, g, u, t in marker_data():
        x = np.array([u, 1 - u])
        mu = model(s, a, x, t)
        val, who, y = phase(s, a, t, mu)
        out.append([s, a, g, u, t, val, who, y, *(mu - R * t * np.log(x))])
    return out


def dense(laws):
    rows = []
    for law in laws:
        key = law if isinstance(law, str) else law.key
        for a in ("F", "Cl"):
            for q in PHASES[:6]:
                s = q["system"]
                for v in np.linspace(0.005, 0.995, 199):
                    x = np.array([v, 1 - v])
                    t, solid, f = point(s, a, x, leaf(s, a, law))
                    rows.append([key, s, a, v, t, solid, f])
    save("liquidus", "law system anion x_first calc solid y", rows)


if __name__ == "__main__":
    limit()
    laws = [item for item in finalists() if item.share == "free"]
    history(laws)
    dense(
        [
            "SP",
            "ideal",
            Law(),
            Law(("direct", "screen"), 2),
            Law(("cluster", "smooth"), 2),
        ]
    )
    save(
        "old_drives",
        "system anion source x_first T drive solid y mu1E mu2E",
        observation(Law()),
    )

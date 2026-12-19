"""Common-crystal equilibrium on the three chloride sources."""

import numpy as np
from scipy.optimize import brentq
import multiprocessing as mp
from context42 import IDS, DATA, OUT, save, R, scores, fmt
from coex42 import start, equilibrium, pack, MODELS
from lattice42 import last, wells, grid, vector
from chloride_phase42 import onset42, pure, dissolve, pair
from path42 import records, measures
import network42  # noqa:F401

NAMES = [
    "38",
    "SP",
    "Lu",
    "full0",
    "full1",
    "odd1",
    "center1",
    "lead1",
    "odd0",
    "swapLK",
    "freeze0",
    "freeze1",
    "enthalpy0",
    "enthalpy1",
    "thermal0",
    "thermal1",
]
PENALTIES = [24700, 100000]


def binary_start(name, s, x, W):
    if s == "LN":
        return onset42(name, "Lu", s, tuple(x))
    assert s == "LK"

    # Both bulk and composition of liquid are in the miscibility gap here.
    def plane(t):
        f = lambda z: R * t * np.log(z / (1 - z)) + W * (1 - 2 * z)
        y = brentq(f, 1.0e-14, 0.2, xtol=1.0e-18)
        a, b = pair(y, t, W, 0.0)
        assert abs(a - b) < 1e-5 and y < min(x)
        return dissolve(s, t, a - pure(s, t), MODELS[name])

    h = brentq(lambda t: plane(t)[0], 540, 760)
    return h, plane(h)[1]


def critical(name, W):
    x0 = equilibrium(name, W, "LK")
    tri = equilibrium(name, W, "LNK")
    out = []
    for typ, q in [("minimum", x0), ("triple", tri)]:
        if q is None:
            continue
        data = pack(q)
        out.append(dict(name=name, W=W, case=typ, **data))
    return out


def data(p):
    name, W = p
    react = critical(name, W)
    rows = []
    hist = []
    for i, s, x, h, t, c in records():
        if s == "LNK":
            result = start(name, W, x)
            low = pack(result)
            bot = result["t"]
        else:
            bot, incipient = binary_start(name, s, x, W)
            low = {
                k: ""
                for k in [
                    "Y",
                    "w",
                    "residual",
                    "excess",
                    "min_curv",
                    "mass",
                    "valid",
                    "positive",
                ]
            }
            low.update(t=bot, x=fmt(incipient))
        top, y = last(name, s, x, W)
        assert top >= bot - 1.0e-6
        if s == "LNK":
            d = MODELS[name](s, "Cl", x, top) + pure(s, top)
            assert abs(wells(d, top, W, 600)[0][0]) < 1e-4, (p, i)
            assert vector(grid(1200), d, top, W).max() < 1e-4
        rows.append(
            dict(
                model=name,
                W=W,
                id=i,
                s=s,
                feed=fmt(x),
                upper=top,
                y=fmt(y),
                lower=bot,
                span=top - bot,
                e_onset=bot - h,
                e_upper=top - t if t else "",
                minus_secondary=top - c[1] if c and c[1] else "",
                **low,
            )
        )
    for i in IDS:
        q = DATA[i]
        if q.a != "Cl" or not set(q.s) <= set("LNK"):
            continue
        t, y = last(name, q.s, np.array(q.x), W)
        hist.append(
            dict(
                model=name,
                W=W,
                id=i,
                s=q.s,
                x=fmt(q.x),
                obs=q.t,
                pred=t,
                e=t - q.t,
                y=fmt(y),
                source=q.source,
            )
        )
    return react, rows, hist


def main():
    with mp.Pool(4) as pool:
        tab = pool.map(data, [(n, w) for n in NAMES for w in PENALTIES])
    reactions = []
    rows = []
    hist = []
    summary = []
    past = []
    for r, a, b in tab:
        reactions += r
        rows += a
        hist += b
        n = a[0]["model"]
        W = a[0]["W"]
        for s in ["LN", "LK", "NK", "LNK", "all"]:
            subset = [q for q in b if q["s"] == s or s == "all"]
            past.append(
                dict(
                    W=W,
                    s=s,
                    **scores(
                        [q["id"] for q in subset],
                        [q["e"] for q in subset],
                        n,
                        "history",
                    ),
                )
            )
        for g in ["Lu", "LuB", "LuT", "Ding"]:
            for k in (
                ["onset", "secondary"] if g == "Ding" else ["upper", "onset", "both"]
            ):
                fields = {
                    "onset": ["e_onset"],
                    "secondary": ["minus_secondary"],
                    "upper": ["e_upper"],
                    "both": ["e_onset", "e_upper"],
                }[k]
                e = [
                    (q["id"], j, q[j], q["s"])
                    for q in a
                    if q["id"].startswith(g)
                    for j in fields
                    if q[j] != ""
                ]
                ids = [v[0] for v in e]
                vals = [v[2] for v in e]
                m = np.argmax(abs(np.array(vals)))
                systems = sorted(set(v[3] for v in e))
                summary.append(
                    dict(
                        model=n,
                        W=W,
                        group=g,
                        metric=k,
                        worst=ids[m],
                        event=e[m][1],
                        equal_rms=np.mean(
                            [
                                np.mean([v[2] ** 2 for v in e if v[3] == sys])
                                for sys in systems
                            ]
                        )
                        ** 0.5,
                        systems_pass=sum(
                            max(abs(v[2]) for v in e if v[3] == sys) < 10
                            for sys in systems
                        ),
                        **measures(vals),
                    )
                )
        print(
            n,
            W,
            *(round(v["peak"], 2) for v in summary[-11:] if v["metric"] == "both"),
            round(past[-1]["peak_K"], 2),
        )
    for k, v in [
        ("reactions", reactions),
        ("events", rows),
        ("history", hist),
        ("new_scores", summary),
        ("old_scores", past),
    ]:
        save(OUT / ("shared_" + k + ".csv"), v)


if __name__ == "__main__":
    main()

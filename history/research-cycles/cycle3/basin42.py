"""Grouped numerical OPA test, target cost and uncertainty agreement."""

from context42 import OUT, read, save, fmt
from lattice42 import MODELS, last, pure
from chloride_phase42 import upper42, onset42
from shared42 import binary_start, NAMES, PENALTIES
import numpy as np
from scipy.optimize import brentq
from collections import defaultdict
import multiprocessing as mp

X = [0, 10, 20, 29, 34.9, 39.9, 41.4, 42, 45, 45.1, 50, 60, 70, 80, 89.91, 100]
LOW = [None, 353, 352, 352, 352, 352, 352, 352, 352, 352, 352, 353, 351, 352, 350, None]
TOP = [607, 568, 512, 452, 416, 371, 357, 357, 390, 392, 454, 553, 631, 688, 736, 774]


def metrics(pairs, delta=None):
    s = defaultdict(list)
    for i, k, e in pairs:
        s[k].append(e)
    arr = np.abs([v for _, _, v in pairs])
    j = np.argmax(arr)
    rank = sorted([(max(abs(np.array(s[k]))), k) for k in s], reverse=True)
    return dict(
        n=len(arr),
        systems=len(s),
        rms=np.mean(arr**2) ** 0.5,
        equal=np.mean([np.mean(np.square(a)) for a in s.values()]) ** 0.5,
        peak=arr[j],
        worst=pairs[j][0],
        worst3=" ".join(f"{k}={v:.5f}" for v, k in rank[:3]),
        over40=sum(arr > 40),
        pass10=sum(arr < 10),
        allpass=sum(v < 10 for v, k in rank),
        width=delta if delta else "",
        inside=sum(arr <= delta) if delta else "",
        maxoutside=max(max(arr) - delta, 0) if delta else "",
        rmsoutside=np.mean(np.maximum(arr - delta, 0) ** 2) ** 0.5 if delta else "",
    )


def read_rows(name, W):
    MODELS[name]

    def accept(q):
        return q["model"] == name and (
            q["sol"] == "base" if W == 0 else int(q["W"]) == W
        )

    if W == 0:
        raw = read(OUT / "net_history.csv")
        old = [(q["id"], q["s"], float(q["e"])) for q in raw if accept(q)]
        new = read(OUT / "net_events.csv")
    else:
        old = [
            (q["id"], q["s"], float(q["e"]))
            for q in read(OUT / "shared_history.csv")
            if accept(q)
        ]
        new = read(OUT / "shared_events.csv")
    lu = [
        (q["id"] + "_" + k[-5:], q["s"], float(q[k]))
        for q in new
        if accept(q) and q["id"].startswith("Lu")
        for k in ["e_onset", "e_upper"]
        if q[k]
    ]
    assert len(old) == 68 and len(lu) == 18
    return old, lu


def data(p):
    name, W = p
    old, lu = read_rows(name, W)
    rows = []
    upper = []
    lower = []
    anchors = []
    a = []
    x = np.array([0.582, 0.418])
    if W:
        t0, x0 = binary_start(name, "LK", x, W)
    else:
        t0, x0 = onset42(name, "base", "LK", tuple(x))
    for j, (y, u, b) in enumerate(zip(X, TOP, LOW)):
        r = y / 100
        x = np.array([1 - r, r])
        if r in [0, 1]:
            t = brentq(lambda t: pure("LK", t)[int(r)], 800, 1100)
            anchors.append((str(j), "LK", t - u - 273.15))
            z = x
        else:
            if W:
                t, z = last(name, "LK", x, W)
            else:
                t, _, z = upper42(name, "base", "LK", x)
            upper.append(("B" + str(j), "LK", t - u - 273.15))
            lower.append(("BE" + str(j), "LK", t0 - b - 273.15))
        rows.append(
            dict(
                model=name,
                W=W,
                id=j,
                xK=r,
                obs=u + 273.15,
                pred=t,
                e=t - u - 273.15,
                y=fmt(z),
                te=273.15 + b if b else "",
                pe=t0 if b else "",
                de=t0 - b - 273.15 if b else "",
                xE=x0[1],
                invariant=t0,
                errE=t0 - 625.15,
            )
        )
    for k, tests, delta in [
        ("Basin", upper, 2.0),
        ("lower", lower, None),
        ("pure", anchors, 2.0),
        ("Lu", lu, None),
        ("old", old, None),
        ("numerical", lu + upper, None),
        ("all", old + lu + upper, None),
    ]:
        a.append(dict(model=name, W=W, panel=k, **metrics(tests, delta)))
    return rows, a


def main():
    with mp.Pool(4) as p:
        dat = p.map(data, [(n, w) for n in NAMES for w in [0, *PENALTIES]])
    tab = [q for h, k in dat for q in h]
    met = [q for h, k in dat for q in k]
    save(OUT / "basin_temperatures.csv", tab)
    save(OUT / "basin_scores.csv", met)
    for q in sorted(
        [v for v in met if v["panel"] == "all"], key=lambda v: (v["peak"], v["equal"])
    )[:6]:
        print(q["model"], q["W"], round(q["rms"], 2), round(q["peak"], 2), q["pass10"])


if __name__ == "__main__":
    main()

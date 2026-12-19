"""Common evidence ledger for all five cations, including held-back panels."""

import os
import multiprocessing as mp
from dataclasses import replace
from collections import Counter
import numpy as np

from ladder35 import read, save, CODE
from experiment36 import Sample, SAMPLES, time_data
from validation36 import weighted_slope, cpbase
from multi36 import host, U, T, P, W, POOL
from third36 import observations, vapor
from events36 import TAGS, tie, locate
from rubidium36 import mixed, boundary, assessment, markers, phases, SP_R, hit
from compatible36 import phase, potential, ASSUME, REF
from fullbound36 import C1, C3
from curves36 import chloride

LAWS = {"S": REF, "C1": C1, "C3": C3, "Cinf": ASSUME}
ALL = {**LAWS, "SP": "SP", "35": "35", "ideal": "ideal"}
BASE = {
    "anchor": 20.0,
    "curve": 20.0,
    "cal": 500.0,
    "heatF": 500.0,
    "heatCl": 200.0,
    "slope": 8.0,
}
HEAT = {"cal", "heatF", "heatCl", "repeat"}
NA = np.nan


def records():
    # In the joint audit we can recover four more reported widths.
    for q in SAMPLES:
        if q.tag == "curve" and q.source in ("S3", "S4"):
            q = replace(q, width=3.0)
        yield q
    for s, a, x, y, source in markers():
        yield Sample(s, a, "curve", source, (x[0], 1 - x[0]), y[0], y[0])
    for s, a, x, t, ref, role, width in phases():
        k = {"primary": "anchor", "other": "rb_other"}.get(role, role)
        yield Sample(s, a, k, ref, tuple(x), t, t, float(width or "nan"))
    for (s, a), row in SP_R.items():
        if row["Tcal"]:
            t = float(row["Tcal"])
            for u in np.arange(1, 20) * 0.05:
                x = np.array([u, 1 - u])
                yield Sample(
                    s, a, "cal", row["eq"], tuple(x), t, assessment(s, a, x, t)[2]
                )
    y, w = hit("S")[4:6]
    yield Sample("LR", "F", "slope", "3", (0.5, 0.5), 0.0, y, w)
    for row in read("kang", "inputs"):
        r = float(row["Rb_percent"]) / 100
        if r in (0.0, 1.0):
            continue
        for direction in ("heat", "cool"):
            val = row["liquid_" + direction]
            if val == "-" or "*" in val:
                continue
            t = float(val) + 273.15
            yield Sample("NR", "Cl", "kang_" + direction, "Kang", (1 - r, r), t, t)
    for s, a, k, label, x, t in observations():
        if k in ("both", "printed", "S5"):
            yield Sample(s, a, k, label, tuple(x), t, t)
        elif k == "four" and label == "INL":
            yield Sample(s, a, "INL", label, tuple(x), t, t)
    yield Sample(CODE, "F", "vapor", "Sekiguchi", tuple(host(U)), T, P, W)


DATA = list(records())
TAG = np.array([q.tag for q in DATA])
SYSTEM = np.array([q.s for q in DATA])
ANION = np.array([q.a for q in DATA])
KEY = np.array([q.id for q in DATA])
WIDTH = np.array([q.width for q in DATA])
RB = np.char.find(SYSTEM, "R") >= 0
LI = np.char.find(SYSTEM, "L") >= 0
MASKS = {
    tag: TAG == tag
    for tag in dict.fromkeys(TAG)
    if tag not in ("both", "printed", "S5")
}
for k in ("printed", "S5"):
    MASKS["section_" + k] = np.isin(TAG, [k, "both"])
for tag in ("curve", "anchor", "cal"):
    for k, mask in (
        ("original", ~RB),
        ("Rb", RB),
        ("F", ANION == "F"),
        ("Cl", ANION == "Cl"),
        ("Li", LI),
        ("rest", ~LI),
    ):
        MASKS[tag + "_" + k] = (TAG == tag) & mask
MASKS["thesis_clear"] = np.array(
    [q.source == "thesis" and q.t not in (845.5, 794.7) for q in DATA]
)
MASKS["Dixon_heat"] = np.array(
    [q.tag == "curve" and q.source in ("S3", "S4") for q in DATA]
)
MASKS["thesis"] = np.array([q.source == "thesis" for q in DATA])
MASKS["transfer"] = np.isin(TAG, ["triple", "quad", "rb_other", "INL"])
SLOPES = {}
for i in np.where(TAG == "slope")[0]:
    q = DATA[i]
    t, sd = time_data(q.source, q.x[0])
    base = hit("S")[2] if q.s == "LR" else np.array(q.x) @ cpbase(q.s, q.a)
    SLOPES[i] = t, sd, base


def predict(law, i):
    q = DATA[i]
    s, a, x, t = q.s, q.a, np.array(q.x), q.t
    base, r = (law, 0.0) if isinstance(law, str) else ("S", law.shift)
    if q.tag == "vapor":

        def mu(s, a, x, t):
            return mixed(s, a, x, t, law, full=False)[0]

        return vapor(mu if isinstance(law, str) else law), ""
    if q.tag == "slope":
        ts, sd, h0 = SLOPES[i]
        # The T-independent correction cancels from this slope.
        h = np.array([mixed(s, a, x, v, base, r)[2] for v in ts])
        return weighted_slope(ts, h0 * ts + h, 1 / sd**2), ""
    if q.tag in HEAT:
        h = mixed(s, a, x, t, base, r)[2]
        return h if isinstance(law, str) else h + potential(law, s, a, x)[1], ""
    if isinstance(law, str):
        return boundary(s, a, x, law)
    return phase(law, s, a, x)


def errors(law, idx=None, details=None):
    if idx is None:
        idx = range(len(DATA))
    e = []
    for i in idx:
        q = DATA[i]
        pred, sol = predict(law, i)
        diff = pred - q.target
        e.append(diff)
        if details is not None:
            details.append(
                [
                    i,
                    q.s,
                    q.a,
                    q.tag,
                    q.source,
                    "/".join(map(str, q.x)),
                    q.t,
                    q.target,
                    q.width,
                    pred,
                    diff,
                    diff / q.width,
                    sol,
                ]
            )
    return np.asarray(e)


def score(e, m):
    z = e[m]
    ids = KEY[m]
    labels, ix, counts = np.unique(ids, return_inverse=True, return_counts=True)
    weights = 1 / (counts[ix] * len(labels))
    f = np.isfinite(z)
    widths = WIDTH[m]
    covered = np.isfinite(widths)
    subset = abs(z[covered] / widths[covered])
    tail = z[abs(z).argmax()]
    k = ids[abs(z).argmax()]
    return [
        len(z),
        len(labels),
        np.sum(~f),
        np.sqrt(weights @ z**2),
        np.sqrt(np.mean(z**2)),
        np.mean(z),
        abs(tail),
        k,
        tail,
        covered.sum(),
        np.sum(subset <= 1),
        np.sqrt(np.mean(subset**2)) if len(subset) else NA,
        np.max(subset) if len(subset) else NA,
    ]


HEADER = (
    "n systems missing balanced rms bias peak worst signed widths inside wrms wpeak"
)


def evaluate(item):
    name, law = item
    rows = []
    e = errors(law, details=rows)
    scores = [[name, k, *score(e, m)] for k, m in MASKS.items()]
    ind = []
    for tag in (*BASE, "rb_other", "triple"):
        for key in np.unique(KEY[TAG == tag]):
            mask = (TAG == tag) & (KEY == key)
            ind.append([name, tag, key, "all", *score(e, mask)])
            if tag == "curve":
                for g in sorted({q.source for q, m in zip(DATA, mask) if m}):
                    sub = mask & np.array([q.source == g for q in DATA])
                    ind.append([name, tag, key, g, *score(e, sub)])
    return [[name, *q] for q in rows], scores, ind


def invariants():
    out = []
    for m, law in ALL.items():
        if isinstance(law, str):
            law = POOL["Muggianu" if m == "SP" else m]
        for spec in TAGS:
            a, s, branch, st, src = spec
            ref = locate(src)
            status, result = tie(spec, law)
            row = [m, s, a, branch, src, st, status]
            if result is None:
                out.append(row + [""] * 10)
                continue
            x, t, y, f, typ, margin, who = result
            xr, tr, kind = ref if ref else (np.full(len(x), np.nan), np.nan, "")
            out.append(
                [
                    *row,
                    typ,
                    kind,
                    t,
                    tr,
                    t - tr,
                    max(abs(x - xr)),
                    min(f),
                    margin,
                    who,
                    "/".join(map(str, x)),
                ]
            )
    save(
        "audit_ties",
        "law s a branch source solids status reaction expected T reference error dx min_fraction margin competitor x",
        out,
    )


def boxes():
    for s, src, x, t, dx, dt in chloride():
        yield s, "Cl", src, [x, x - dx, x + dx], [t, t - dt, t + dt]
    for s, a, x, t, src in markers():
        yield s, a, src, x, t


def graphical():
    points = []
    group = []
    for m, law in ALL.items():
        chosen = []
        for s, a, src, u, t in boxes():
            z = [
                (
                    boundary(s, a, [x, 1 - x], law)
                    if isinstance(law, str)
                    else phase(law, s, a, np.array([x, 1 - x]))
                )[0]
                for x in u
            ]
            gap = (
                min(max(0.0, p - t[2], t[1] - p) for p in z)
                if np.isfinite(z).all()
                else NA
            )
            points.append([m, s, a, src, *u, *t, *z, gap])
            chosen.append(("R" in s, z[0] - t[0], gap))
        for rb in (True, False):
            w = np.array([q[1:] for q in chosen if q[0] == rb])
            group.append(
                [
                    m,
                    "Rb" if rb else "original_Cl",
                    len(w),
                    np.sum(w[:, 1] == 0),
                    *np.max(abs(w), axis=0),
                    *np.sqrt(np.mean(w * w, axis=0)),
                ]
            )
    save(
        "audit_pixels",
        "law s a ref x lo hi target low high calc left right gap",
        points,
    )
    save("audit_graph", "law subset n hit3 peak gap_peak rms gap_rms", group)


def main():
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        tabs = pool.map(evaluate, ALL.items())
    for i, (suffix, head) in enumerate(
        [
            ("points", "id s a tag ref x T target width calc error normalized solid"),
            ("scores", "group " + HEADER),
            ("systems", "tag chemistry source " + HEADER),
        ]
    ):
        save("audit_" + suffix, "law " + head, [v for tab in tabs for v in tab[i]])
    print("Evidence by block", Counter(TAG))
    invariants()
    graphical()


if __name__ == "__main__":
    main()

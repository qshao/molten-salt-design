"""Group transfer, strict goal, competing contacts and vapor for ternary associations."""

import os
import multiprocessing as mp
import numpy as np
from ladder35 import save, read, R
from audit36 import MASKS, DATA, KEY, SYSTEM, ANION, RB
from association36 import LIB, shift, guard
from ten36 import stats, COLUMNS, VALID, EXTRA
from multi36 import pure_pressure, T, U, P, W, host
from events36 import tie, locate, TAGS
from rubidium36 import drives
from fullbound36 import ORDER
from third36 import vapor

M = MASKS["transfer"] | MASKS["section_S5"]
GROUPS = {
    "triple": MASKS["triple"],
    "transfer": MASKS["transfer"],
    "section_S5": MASKS["section_S5"],
    "larger": M,
    "combined": VALID,
    "alternates": EXTRA,
    "non_Rb": M & ~RB,
    "Rb": M & RB,
}
NAMES = [z.key for z in LIB]
MODES = ["peak", "count", "rms"]


def data():
    base = np.full(len(DATA), np.nan)
    for q in read("audit_points"):
        if q["law"] == "C1":
            base[int(q["id"])] = float(q["error"])
    out = np.tile(base, (len(NAMES), 1))
    for q in read("cluster_points"):
        out[NAMES.index(q["law"]), int(q["id"])] = float(q["error"])
    assert np.isfinite(out[:, EXTRA]).all()
    assert np.allclose(base[M], out[0, M], atol=1e-6)
    return out


def choose(err, mask, mode):
    systems = np.unique(KEY[mask])
    rms = np.sqrt(
        np.mean(
            [np.mean(err[:, mask & (KEY == s)] ** 2, axis=1) for s in systems], axis=0
        )
    )
    misses = np.sum(abs(err[:, mask]) >= 10, axis=1)
    peak = abs(err[:, mask]).max(1)
    order = {
        "peak": (rms, misses, peak),
        "count": (rms, peak, misses),
        "rms": (misses, peak, rms),
    }
    return np.lexsort(order[mode])[0]


def folds():
    for key in np.unique(KEY[M]):
        yield "system", key, KEY == key
    for a in ("F", "Cl"):
        yield "anion", a, ANION == a
    for c in ORDER:
        yield "cation", c, np.char.find(SYSTEM, c) >= 0


def select(e):
    rows = []
    calls = []
    nominate = {0}
    for name in ["triple", "transfer", "larger", "section_S5", "non_Rb"]:
        train = GROUPS[name]
        for mode in MODES:
            idx = choose(e, train, mode)
            law = LIB[idx]
            nominate.add(idx)
            for tag, m in GROUPS.items():
                rows.append([name, mode, law.key, tag, *stats(e[idx], m)])
    save("cluster_select", "train mode law group " + COLUMNS, rows)
    cv = []
    for mode in MODES:
        for typ, key, test in folds():
            idx = choose(e, M & ~test, mode)
            law = LIB[idx]
            cv.append(
                [mode, typ, key, law.key, (M & ~test).sum(), *stats(e[idx], M & test)]
            )
            for i in np.where(M & test)[0]:
                calls.append([mode, typ, key, i, law.key, e[idx, i]])
    save("cluster_held", "mode omit key law train_n " + COLUMNS, cv)
    save("cluster_predictions", "mode omit key id law error", calls)
    totals = []
    for mode in MODES:
        for typ in ["system", "cation", "anion"]:
            prediction = np.full_like(e[0], np.nan)
            for md, fam, key, i, law, v in calls:
                if mode != md or fam != typ:
                    continue
                if not np.isfinite(prediction[i]) or abs(prediction[i]) < abs(v):
                    prediction[i] = v
            assert np.isfinite(prediction[M]).all()
            for tag in ("transfer", "section_S5", "larger"):
                totals.append([mode, typ, tag, *stats(prediction, GROUPS[tag])])
    save("cluster_transfer", "mode omit group " + COLUMNS, totals)
    return nominate


def pressure(law):
    x = host(U)
    u = law("LNKC", "F", x, T)
    act = np.exp(u[-1] / (R * T))
    _, y, t, *_ = shift(law, "LNKC", "F", x, T, True)
    for source in ("piecewise", "first", "thesis"):
        a, b = pure_pressure(source)
        for k in [0] if source == "thesis" else [0, 1, 2]:
            v = a * act + k * b * act**2
            yield [
                law.key,
                source,
                k,
                act,
                1 - y[3] * t / x[3],
                v,
                (v - P) / W,
                int(abs(v - P) <= W),
            ]


def check(law):
    temps = []
    contacts = []
    for i in np.flatnonzero(M):
        q = DATA[i]
        x = np.asarray(q.x)

        def fun(t):
            return max(drives(q.s, q.a, law(q.s, q.a, x, t), t).values())

        grid = np.arange(400.0, 1550.1, 25.0)
        f = np.array([fun(t) for t in grid])
        root_count = (np.diff(np.signbit(f)) != 0).sum()
        from scipy.optimize import brentq

        t = brentq(fun, 400.0, 1550.0)
        slope = (fun(t - 0.01) - fun(t + 0.01)) / 0.02
        temps.append(
            [
                law.key,
                i,
                q.id,
                q.tag,
                q.t,
                t,
                t - q.t,
                root_count,
                slope,
                *guard(law, q.s, q.a, x, t),
            ]
        )
    for spec in TAGS:
        a, s, br, st, src = spec
        status, q = tie(spec, law)
        row = [law.key, s, a, br, st, src, status]
        if q is None:
            contacts.append(row + [""] * 8)
            continue
        x, t, _, phi, typ, err, other = q
        y, tr, w = locate(src) if src else (np.full_like(x, np.nan), np.nan, "")
        contacts.append(
            row
            + [
                typ,
                w,
                t,
                t - tr,
                np.max(abs(x - y)),
                phi.min(),
                err,
                "/".join(map(str, x)),
            ]
        )
    return temps, contacts


def main():
    guards = read("cluster_guard")
    assert min(float(q["curvature"]) for q in guards) > 0
    e = data()
    chosen = select(e)
    rows = []
    for j, law in enumerate(LIB):
        p = vapor(law)
        if abs(p - P) <= W:
            chosen.add(j)
        for tag, m in GROUPS.items():
            rows.append([law.key, tag, p, *stats(e[j], m)])
    for tag, m in GROUPS.items():
        err = e[abs(e).argmin(0), np.arange(len(DATA))]
        rows.append(["oracle", tag, np.nan, *stats(err, m)])
    save("cluster_summary", "law group pressure " + COLUMNS, rows)
    save(
        "cluster_vapor",
        "law source dimer_weight activity Cs_bound pressure normalized inside",
        [row for law in LIB for row in pressure(law)],
    )
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        out = pool.map(check, [LIB[j] for j in sorted(chosen)], chunksize=1)
    save(
        "cluster_scans",
        "law id key tag target T error roots entropy curvature cp bound",
        [v for r, _ in out for v in r],
    )
    save(
        "cluster_ties",
        "law s a branch phases source status type observed T error dx lever other x",
        [v for _, r in out for v in r],
    )


if __name__ == "__main__":
    main()

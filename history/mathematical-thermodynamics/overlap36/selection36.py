"""Internal model selection for the compatibility grammar with entire families omitted."""

import multiprocessing as mp
import os
from itertools import combinations
import numpy as np
from ladder35 import ANIONS, save, read
from compatible36 import LIB, curvature, REF
from audit36 import DATA, TAG, RB, ANION, SYSTEM, KEY, BASE, LAWS, errors, score, HEADER
from fullbound36 import ORDER

PANELS = ["anchor", "curve", "heatF", "heatCl", "cal"]
INCLUDE = np.isin(TAG, PANELS)
OBS = np.flatnonzero(INCLUDE)
SYSTEMS = sorted(set(SYSTEM[INCLUDE]))
ELIGIBLE = [
    x
    for x, row in zip(LIB, read("compatible_scores"))
    if row["law"] == x.key and int(row["stable"])
]
assert set(LAWS.values()) <= set(ELIGIBLE)
assert ELIGIBLE[0] == REF
NAMES = [v.key for v in ELIGIBLE]
CHEMISTRY = [
    (tag, k, (TAG == tag) & (KEY == k))
    for tag in PANELS
    for k in np.unique(KEY[TAG == tag])
]


def probes():
    for dim in range(2, 6):
        for seq in combinations(ORDER, dim):
            xx = [np.diff((0, *w, 5)) / 5 for w in combinations(range(1, 5), dim - 1)]
            if dim == 2:
                xx.extend(np.array([i / 8.0, 1 - i / 8.0]) for i in range(1, 8))
            if dim != 5:
                xx.append(np.full(dim, 1 / dim))
            for a in ANIONS:
                for x in xx:
                    for t in (450.0, 700.0, 1000.0, 1500.0):
                        yield "".join(seq), a, x, t


GRID = list(probes())


def eval_one(law):
    e = errors(law, OBS)
    checks = np.array([curvature(law, *p) for p in GRID])
    j = checks.argmin()
    s, a, x, t = GRID[j]
    return e, [
        law.key,
        len(checks),
        checks[j],
        s,
        a,
        "/".join(map(str, x)),
        t,
        np.sum(~np.isfinite(e)),
    ]


def folds():
    yield "full", "full", np.zeros(len(TAG), bool)
    for k in SYSTEMS:
        yield "pair", k, SYSTEM == k
    for a in ANIONS:
        yield "anion", a, ANION == a
    for k in ORDER:
        yield "cation", k, np.char.find(SYSTEM, k) >= 0


def pools(stable):
    small = np.array([q in LAWS.values() for q in ELIGIBLE])
    small[0] = True
    assert stable[small].all()
    yield "four", small
    medium = np.array(
        [q.kind == "work" and q.mult == 1.0 and q.gate == "field" for q in ELIGIBLE]
    )
    medium[0] = True
    yield "one", stable & medium
    yield "wide", stable


def train(e, tr, plan):
    blocks = []

    def add(m, tag):
        mask = m & tr
        if not np.any(mask):
            return
        d = abs(e[:, mask])
        keys, idx, n = np.unique(KEY[mask], return_inverse=True, return_counts=True)
        w = 1 / (len(keys) * n[idx])
        blocks.extend([np.sqrt(d**2 @ w) / BASE[tag], 0.5 * d.max(1) / BASE[tag]])

    if plan == "systems":
        for tag, k, m in CHEMISTRY:
            add(m, tag)
    else:
        for tag in PANELS:
            if plan == "phase" and tag not in ["anchor", "curve"]:
                continue
            if plan == "markers" and tag != "curve":
                continue
            if plan == "caloric" and tag in ["anchor", "curve"]:
                continue
            for q in (RB, ~RB):
                add((TAG == tag) & q, tag)
    z = np.array(blocks)
    z[~np.isfinite(z)] = np.inf
    return z.max(0), z.mean(0)


def select(e, eligible):
    records = []
    kept = []
    summ = []
    for plan in ("phase", "markers", "systems", "joint", "caloric"):
        for pool, mask in pools(eligible):
            saved = {}
            rows = {"pair": [], "anion": [], "cation": [], "full": []}
            for test, k, drop in folds():
                tr = INCLUDE & ~drop
                mx, av = train(e, tr, plan)
                winner = min(np.flatnonzero(mask), key=lambda i: (mx[i], av[i], i))
                tie = (mx <= mx[winner] + 0.5 / 20) & mask
                testset = INCLUDE if test == "full" else INCLUDE & drop
                assert test == "full" or not np.any(tr & testset)
                cols = [plan, pool, test, k]
                scores = []
                for tag in PANELS:
                    mt = testset & (TAG == tag)
                    if not mt.any():
                        scores.extend([""] * 6)
                        continue
                    sub = e[tie][:, mt]
                    r = score(e[winner], mt)
                    p = abs(sub).max(1)
                    scores.extend(
                        [
                            r[2],
                            r[3],
                            r[6],
                            np.min(p),
                            np.max(p),
                            np.sum(~np.isfinite(p)),
                        ]
                    )
                records.append(
                    [
                        *cols,
                        int(mask.sum()),
                        NAMES[winner],
                        mx[winner],
                        av[winner],
                        tie.sum(),
                        *scores,
                    ]
                )
                saved[test, k] = e[winner]
                rows[test].append((testset, e[winner], winner))
            for test in rows:
                if test == "cation":
                    # A chemistry is predicted twice. Keep the larger absolute residual.
                    vals = np.full(e.shape[1], 0.0)
                    ids = np.full(len(vals), -1)
                    seen = np.zeros(len(vals))
                    for m, v, i in rows[test]:
                        take = m & (
                            (seen == 0) | (abs(v) > abs(vals)) | (~np.isfinite(v))
                        )
                        seen += m
                        vals[take], ids[take] = v[take], i
                    assert np.all(seen[INCLUDE] == 2)
                else:
                    vals = np.full(e.shape[1], np.nan)
                    ids = np.full(len(vals), -1)
                    for m, v, i in rows[test]:
                        vals[m], ids[m] = v[m], i
                assert np.all(ids[INCLUDE] >= 0)
                for tag in PANELS:
                    for who, g in [("all", INCLUDE), ("Rb", RB), ("original", ~RB)]:
                        m = (TAG == tag) & g
                        if m.any():
                            summ.append([plan, pool, test, who, tag, *score(vals, m)])
                for i in OBS:
                    q = DATA[i]
                    kept.append(
                        [plan, pool, test, i, q.s, q.a, q.tag, NAMES[ids[i]], vals[i]]
                    )
    cols = "plan pool test "
    save(
        "selection_folds",
        cols
        + "held pool_size choice max_score avg_score close "
        + " ".join(
            k + "_" + v
            for k in PANELS
            for v in (
                "missing",
                "rms",
                "peak",
                "close_min",
                "close_max",
                "close_missing",
            )
        ),
        records,
    )
    save("selection_scores", cols + "group tag " + HEADER, summ)
    save("selection_values", cols + "id s a tag choice error", kept)


def main():
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        results = pool.map(eval_one, ELIGIBLE, chunksize=3)
    checks = [q[1] for q in results]
    eligible = np.array([q[2] > 0 for q in checks])
    save("selection_guards", "law probes curvature s a x T unbracketed", checks)
    e = np.full((len(results), len(DATA)), np.nan)
    e[:, OBS] = np.stack([q[0] for q in results])
    save(
        "selection_matrix",
        "law " + " ".join("r" + str(i) for i in OBS),
        ([k, *v[OBS]] for k, v in zip(NAMES, e)),
    )
    select(e, eligible)


if __name__ == "__main__":
    main()

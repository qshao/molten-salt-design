"""Paired perturbations of five-cation S and three compatibility variants."""

from dataclasses import replace
from itertools import combinations, product
import multiprocessing as mp
import os

import numpy as np
from scipy.stats import qmc
from ladder35 import save, ANIONS
from sensitivity36 import BOX, LABELS
from fullbound36 import ORDER
from compatible36 import curvature, matrices
from rubidium36 import state_args, polar
from audit36 import errors, score, MASKS, TAG, KEY, LAWS, HEADER, DATA

LABEL = LABELS + ["rRb"]
LIMIT = np.r_[BOX["joint"], 0.01]
TASKS = "anchor curve heatF heatCl slope cal triple quad INL vapor rb_other transfer curve_Li curve_rest curve_Rb curve_original curve_Cl curve_F".split()
IDX = np.where(np.logical_or.reduce([MASKS[k] for k in TASKS]))[0]


def design():
    yield "central", 0, np.zeros(10)
    for k, d in enumerate(LABEL):
        for sign in (1, -1):
            yield d, sign, np.eye(10)[k] * sign * LIMIT
    q = qmc.Sobol(10, scramble=True, rng=np.random.default_rng(3610)).random_base2(9)
    for i, v in enumerate((2 * q - 1) * LIMIT):
        yield "joint", i, v


def guards():
    for k in range(2, 6):
        for idx, a in product(combinations(ORDER, k), ANIONS):
            for t in (450.0, 700.0, 1000.0, 1500.0):
                yield "".join(idx), a, np.full(k, 1 / k), t
                if k == 2:
                    for u in (0.2, 0.8):
                        yield "".join(idx), a, np.array([u, 1 - u]), t


GRID = list(guards())


def run(row):
    label, n, r = row
    data = []
    stable = []
    for m, law in LAWS.items():
        q = replace(law, shift=tuple(r))
        e = np.full(len(DATA), np.nan)
        e[IDX] = errors(q, IDX)
        v = np.array([curvature(q, *args) for args in GRID])
        j = v.argmin()
        s, a, x, t = GRID[j]
        stable.append(
            [
                m,
                label,
                n,
                len(v),
                np.sum(v <= 0),
                v[j],
                s,
                a,
                x[0],
                t,
                np.sum(~np.isfinite(e[IDX])),
            ]
        )
        for k in TASKS:
            mask = MASKS[k]
            data.append([m, label, n, k, *score(e, mask)])
        for key in ("LRF", "LRCl", "LKF", "LKCl", "LCF", "LCCl"):
            data.append([m, label, n, key, *score(e, (TAG == "curve") & (KEY == key))])
    matrices.cache_clear()
    state_args.cache_clear()
    polar.cache_clear()
    return data, stable


def quantiles(v):
    ok = v[np.isfinite(v)]
    return (
        [
            len(v),
            len(v) - len(ok),
            np.min(ok),
            *np.quantile(ok, [0.5, 0.9, 0.95]),
            np.max(ok),
        ]
        if len(ok)
        else [len(v), len(v), *([np.nan] * 5)]
    )


def main():
    points = list(design())
    save(
        "stress_design",
        "set sample " + " ".join(LABEL),
        [[k, i, *r] for k, i, r in points],
    )
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        records = pool.map(run, points, chunksize=2)
    data = [q for rows, _ in records for q in rows]
    checks = [q for _, rows in records for q in rows]
    save("stress_scores", "law set sample group " + HEADER, data)
    save(
        "stress_guards",
        "law set sample probes nonpositive curvature s a x_first T unbracketed",
        checks,
    )
    summ = []
    paired = []
    stats = ["balanced", "peak", "inside", "bias"]
    keys = list(dict.fromkeys(v[3] for v in data))
    groups = {}
    for m, k, i, b, *items in data:
        if k == "joint":
            groups.setdefault((m, b), []).append(items)
    for b in keys:
        v = np.array([groups[m, b] for m in LAWS], object)
        for stat in stats:
            w = v[:, :, HEADER.split().index(stat)].astype(float)
            for j, m in enumerate(LAWS):
                summ.append([m, b, stat, *quantiles(w[j])])
            if stat in ("balanced", "peak"):
                for i, j in combinations(range(len(LAWS)), 2):
                    diff = w[j] - w[i]
                    paired.append(
                        [
                            list(LAWS)[j],
                            list(LAWS)[i],
                            b,
                            stat,
                            np.sum(diff < -1e-8),
                            np.sum(diff > 1e-8),
                            *quantiles(diff),
                        ]
                    )
    for m in LAWS:
        low = np.array([row[5] for row in checks if row[:2] == [m, "joint"]])
        summ.append([m, "guard", "curvature", *quantiles(low)])
    cols = "n missing min median q90 q95 max"
    save("stress_summary", "law group statistic " + cols, summ)
    save("stress_paired", "law comparator group statistic wins losses " + cols, paired)


if __name__ == "__main__":
    main()

"""Train robust rankings in nested group splits within a continuous sublibrary.

Model choices vary across folds. External measurements remain outside ranking.
The eligible screen has access to intended elements but no target observations.
"""

from dataclasses import replace
from itertools import product
import os
import multiprocessing as mp
import numpy as np
from scipy.stats import qmc

from experiment36 import (
    COLUMNS,
    CONTROL,
    PANEL,
    TAG,
    BIN,
    scores,
    splits,
    residuals,
    guard,
    risk,
    summarize,
    GROUP,
    WIDTH,
)
from ladder35 import save
from smooth36 import Blend
from sensitivity36 import BOX, params

N = 6
LAWS = [CONTROL[0]] + [
    Blend(power, power, strain, field, trigger, source, entropy)
    for power, strain, field, trigger, source, entropy in product(
        [6, 12, 36],
        ["local", "shared", "axis"],
        ["bare", "mutual"],
        ["fusion", "elastic"],
        ["field", "work"],
        ["frozen", "mobile", "off"],
    )
]
SCOPES = {
    "tight": np.array([True] + [m.entropy != "off" for m in LAWS[1:]]),
    "wide": np.ones(len(LAWS), bool),
    "off": np.array([True] + [m.entropy == "off" for m in LAWS[1:]]),
    "restricted": np.array(
        [True]
        + [
            m.entropy != "off"
            and m.strain == "shared"
            and m.field == "mutual"
            and m.low == "fusion"
            for m in LAWS[1:]
        ]
    ),
}
TASKS = [
    ("curves", PANEL[:4], "ideal"),
    ("all", PANEL, "ideal"),
    ("tail", PANEL, "tail"),
    ("tail4", PANEL[:4], "tail"),
]


def design(seed, n=N):
    sampler = qmc.Sobol(9, scramble=True, rng=np.random.default_rng(seed))
    return np.vstack([np.zeros(9), (2 * sampler.random_base2(n) - 1) * BOX["joint"]])


def single(job):
    j, v = job
    m = replace(LAWS[j], params=params(v))
    g = np.array([q[4:7] for q in guard(m)])
    return residuals(m), g.min(0)


def grid(pool, values, indices):
    # Use the same ideal normalizer under each perturbation.
    e0 = residuals(LAWS[0])
    e = np.full((len(values), len(LAWS), len(TAG)), np.nan)
    e[:, 0] = e0
    guard_values = np.full((len(values), len(LAWS), 3), np.nan)
    guard_values[:, 0] = 1.0
    for k, v in enumerate(values):
        jobs = [(j, v) for j in indices]
        data = pool.map(single, jobs, chunksize=3)
        for j, (err, g) in zip(indices, data):
            e[k, j] = err
            guard_values[k, j] = g
        if k % 4 == 0:
            print("design", k, "of", len(values) - 1, flush=True)
    return e, guard_values


def order(a, b, mode):
    if mode == "center":
        return a[0], b[0]
    if mode == "max":
        return np.max(a, axis=0), np.mean(b, axis=0)
    if mode == "q90":
        return np.maximum(a[0], np.quantile(a, 0.90, axis=0, method="higher")), np.mean(
            b, axis=0
        )
    raise ValueError(mode)


def pick(e, gv):
    rows = []
    choices = {}
    trace = []
    valid = (gv > 0).all(2)
    for plan, panels, scale in TASKS:
        for split, block, mask in splits():
            active = BIN & ~mask if split != "full" else BIN
            ab = np.stack([risk(x, active, panels, scale=scale) for x in e])
            for mode in ("center", "q90", "max"):
                a, b = order(ab[:, 0, :], ab[:, 1, :], mode)
                ok = valid[0] if mode == "center" else valid.all(0)
                if split == "full":
                    trace.extend(
                        [
                            [
                                plan,
                                mode,
                                j,
                                spec.key,
                                int(ok[j]),
                                a[j],
                                b[j],
                                ab[0, 0, j],
                                np.max(ab[:, 0, j]),
                                *gv[:, j].min(0),
                            ]
                            for j, spec in enumerate(LAWS)
                        ]
                    )
                for scope, reg in SCOPES.items():
                    allowed = ok & reg & np.isfinite(a) & np.isfinite(b)
                    ids = np.where(allowed)[0]
                    i = min(ids, key=lambda j: (a[j], b[j], j))
                    choices[plan, scope, mode, split, block] = i
                    rows.append(
                        [
                            plan,
                            scope,
                            mode,
                            split,
                            block,
                            i,
                            LAWS[i].key,
                            a[i],
                            b[i],
                            len(ids),
                            active.sum(),
                        ]
                    )
    save(
        "robust_folds",
        "plan scope mode split block index law max_ratio mean_ratio eligible train",
        rows,
    )
    save(
        "robust_training",
        "plan mode index law eligible max_ratio mean_ratio center_max net_max curvature entropy Cp",
        trace,
    )
    return choices


def assembled(e, chosen, family, split):
    """Assign held responses only after selection, in every assessment draw."""
    vv = []
    for sp, bl, mask in splits():
        if split != sp:
            continue
        index = chosen[(*family, sp, bl)]
        if split == "full":
            return e[:, index]
        vv.append(np.where(mask, e[:, index], 0.0))
    mat = np.stack(vv)
    if split == "cation":
        return np.take_along_axis(mat, abs(mat).argmax(0)[None, :, :], axis=0)[0]
    return mat.sum(0)


def evaluate(e, gv, chosen):
    rows = []
    stress = []
    proof = []
    for i in sorted(set(chosen.values())):
        if i:
            proof.append(
                [
                    i,
                    LAWS[i].key,
                    *gv[:, i].min(0),
                    (gv[:, i].min(1) <= 0).sum(),
                    np.sum(~np.isfinite(e[:, i]).all(1)),
                ]
            )
    for plan, scope, mode in sorted({k[:3] for k in chosen}):
        for sp in ("full", "pair", "anion", "cation"):
            v = assembled(e, chosen, (plan, scope, mode), sp)
            mask = BIN if sp != "full" else np.ones_like(BIN)
            lab = [plan, scope, mode, sp]
            rows.extend(scores(v[0], lab, mask))
            for tag in (*PANEL, "triple", "quad"):
                m = mask & (TAG == tag)
                if not m.any():
                    continue
                r, p = summarize(v[1:], m)
                idx = np.argmax(abs(v[1:, m]))
                j, k = np.unravel_index(idx, v[1:, m].shape)
                widths = m & np.isfinite(WIDTH)
                nw = widths.sum()
                freq = np.sum(abs(v[1:, widths]) <= WIDTH[widths], axis=1)
                stress.append(
                    [
                        *lab,
                        tag,
                        m.sum(),
                        r.mean(),
                        np.median(r),
                        np.quantile(r, 0.95),
                        r.max(),
                        p.mean(),
                        np.median(p),
                        np.quantile(p, 0.95),
                        p.max(),
                        j + 1,
                        GROUP[m][k],
                        np.where(m)[0][k],
                        nw,
                        freq.min(),
                        freq.mean(),
                        freq.max(),
                    ]
                )
    save("robust_checks", "index law curvature entropy Cp fail unbracketed", proof)
    save("robust_transfer", "plan scope mode split " + COLUMNS, rows)
    save(
        "robust_assessment",
        "plan scope mode split tag n rms_mean rms_median rms_q95 rms_max peak_mean peak_median peak_q95 peak_max draw group id widths inside_min inside_mean inside_max",
        stress,
    )


def main():
    rng1, rng2 = design(36612), design(36613)
    save(
        "robust_design",
        "usage draw rLi rNa rK rCs rF rCl polar mad n",
        [
            [lab, j, *u]
            for lab, g in (("ranking", rng1), ("test", rng2))
            for j, u in enumerate(g)
        ],
    )
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        print("Training with", len(LAWS), "laws", flush=True)
        e, gv = grid(pool, rng1, range(1, len(LAWS)))
        choices = pick(e, gv)
        indices = sorted(set(choices.values()) - {0})
        print("Checking", len(indices), "choices", flush=True)
        test, w = grid(pool, rng2, indices)
        np.testing.assert_allclose(test[0, indices], e[0, indices])
        evaluate(test, w, choices)


if __name__ == "__main__":
    main()

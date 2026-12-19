"""Paired stress test with a nesting, fixed descriptors and isolated perturbations."""

from dataclasses import replace
from collections import Counter, defaultdict
import multiprocessing as mp
import os
import sys
from smooth36 import Blend, store, LOOKUP as SOFT
import numpy as np
from scipy.stats import qmc
from ladder35 import ANIONS, save
from cage36 import M, Inputs, PAIRS
from gates36 import Gate, partition, scales, LOOKUP
from experiment36 import (
    TAG,
    GROUP,
    PANEL,
    WIDTH,
    guard,
    measure,
    SAMPLES,
    system_weight,
)

W = LOOKUP["axis_bare_d0_strain_ff_single"]
NAMES = [
    W,
    replace(W, field="mutual"),
    replace(W, low="elastic"),
    Gate(),
    LOOKUP["local_mutual_d6_strain_ff_taper"],
    Gate("weak"),
]
SOFT_LAWS = [
    SOFT[s]
    for s in (
        "shared_mutual_fusion_12x12_work_mobile",
        "shared_mutual_fusion_0x0_field_frozen",
        "shared_mutual_fusion_12x12_field_frozen",
        "shared_bare_fusion_12x12_field_frozen",
        "axis_mutual_elastic_12x12_work_frozen",
        "axis_bare_fusion_12x12_field_frozen",
    )
]
SOFT_RUN = "--smooth" in sys.argv
if SOFT_RUN:
    NAMES = SOFT_LAWS
PREFIX = "soft_" if SOFT_RUN else ""
BOX = {
    "radii": [0.01] * 6 + [0] * 3,
    "response": [0.0] * 6 + [0.05, 0.05, 0.25],
    "joint": [0.01] * 6 + [0.05, 0.05, 0.25],
    "double": [0.02] * 6 + [0.10, 0.10, 0.50],
}
ORDER = 9
LABELS = ["rLi", "rNa", "rK", "rCs", "rF", "rCl", "polar", "mad", "exponent"]
TAGS = list(PANEL) + ["triple", "quad"]
WEIGHTS = {tag: (TAG == tag, system_weight(TAG == tag)) for tag in TAGS}
DESCRIPTORS = [(s, a) for a in ANIONS for s in PAIRS]
ANCHORS = np.where(TAG == "anchor")[0]
assert [SAMPLES[i].id for i in ANCHORS] == [s + a for s, a in DESCRIPTORS]


def design():
    yield "central", 0, np.zeros(9)
    for j in range(9):
        for sign in (1.0, -1.0):
            yield LABELS[j], int(sign), np.eye(9)[j] * sign * BOX["joint"]
    points = (
        2
        * qmc.Sobol(9, scramble=True, rng=np.random.default_rng(3601)).random_base2(
            ORDER
        )
        - 1
    )
    for k, limits in BOX.items():
        for j, q in enumerate(points):
            yield k, j, q * limits


def params(r):
    return Inputs(tuple(r[:6]), 1 + r[6], M * (1 + r[7]), r[8])


def single(law):
    err = []
    solids = []
    for i, q in enumerate(SAMPLES):
        v, solid, y = measure(q, law)
        err.append(v - q.target)
        if i < 12:
            solids.append(solid)
    flags = guard(law)
    minc, mine, minp = np.min([q[4:7] for q in flags], axis=0)
    e = np.array(err)
    finite = np.isfinite(e)
    code = 0
    comp = []
    for j, (s, a) in enumerate(DESCRIPTORS):
        A, B, p, *_ = scales(s, a, law.core)
        if isinstance(law, Blend):
            args, entropy = store(s, a, law)
            n = int(
                np.argmax([args[0][0][0, 1] / 6, args[1][0][0, 1], args[2][0][0, 1]])
            )
            penalty = entropy[0, 1]
        else:
            m, h, off = partition(s, a, law)
            n = int(round(law.z / m[0, 1]))
            penalty = off[0, 1] * m[0, 1] / law.z
        comp.append(
            [
                A[0, 1] - B[0, 1],
                n,
                penalty,
                solids[j],
                e[j],
            ]
        )
        if n == (1 if isinstance(law, Blend) else law.z):
            code |= 1 << j
    metrics = []
    for tag, (mask, w) in WEIGHTS.items():
        v = e[mask]
        j = np.argmax(abs(v))
        ident = np.where(mask)[0][j]
        inside = (abs(v) <= WIDTH[mask]).sum()
        metrics.append([np.sqrt((v * v) @ w), abs(v[j]), ident, inside])
    return [finite.sum(), minc, mine, minp, code], comp, metrics


def sample(case):
    k, j, r = case
    return k, j, [single(replace(law, params=params(r))) for law in NAMES]


def summ(x):
    if not len(x):
        return [None] * 5
    return np.percentile(x, [0, 5, 50, 95, 100]).tolist()


def trial():
    cases = list(design())
    if not SOFT_RUN:
        save(
            "sensitivity_design", "box index " + " ".join(LABELS), cases_expanded(cases)
        )
    out = []
    stats = defaultdict(list)
    stage = []
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        for i, (k, j, result) in enumerate(pool.imap(sample, cases, chunksize=2)):
            if i % 128 == 0:
                print(i, k, j, flush=True)
            if k == "central":
                baseline = result
            for law, (_, ref, _), (v, comp, metrics) in zip(NAMES, baseline, result):
                ok = int(v[0] == len(TAG) and min(v[1:4]) > 0.0)
                flips = sum(z[1] != y[1] for z, y in zip(ref, comp))
                switch = sum(z[3] != y[3] for z, y in zip(ref, comp))
                sign = sum((z[0] > 0) != (y[0] > 0) for z, y in zip(ref, comp))
                out.append(
                    [
                        law.key,
                        k,
                        j,
                        *v,
                        ok,
                        flips,
                        switch,
                        sign,
                        *[q for m in metrics for q in m],
                    ]
                )
                if k not in BOX:
                    for (s, a), pt in zip(DESCRIPTORS, comp):
                        stage.append([law.key, k, j, s, a, *pt])
                else:
                    stats[law.key, k].append((ok, v, comp, metrics))

    save(
        PREFIX + "sensitivity",
        "law box index n curvature entropy Cp mask ok ngate nsolid nsign "
        + " ".join(
            f"{tag}_{m}" for tag in TAGS for m in ("rms", "peak", "id", "inside")
        ),
        out,
    )
    save(
        PREFIX + "single_factor",
        (
            "law factor sign system anion A_minus_B dominant penalty solid error"
            if SOFT_RUN
            else "law factor sign system anion A_minus_B n log_b solid error"
        ),
        stage,
    )
    rows = []
    members = []
    for (law, k), seq in stats.items():
        _, ref, _ = baseline[[q.key for q in NAMES].index(law)]
        for prefix in (64, 256, 512):
            if len(seq) < prefix:
                continue
            sub = seq[:prefix]
            first = np.array([v for _, v, *_ in sub])
            for j, (s, a) in enumerate(DESCRIPTORS):
                r = ref[j]
                pts = [c[j] for _, v, c, m in sub]
                delta = np.array([p[0] for p in pts])
                e = np.array([p[4] for p in pts])
                members.append(
                    [
                        law,
                        k,
                        prefix,
                        s,
                        a,
                        r[0],
                        r[1],
                        r[3],
                        r[4],
                        sum((p[0] > 0) != (r[0] > 0) for p in pts),
                        sum(p[1] != r[1] for p in pts),
                        sum(p[3] != r[3] for p in pts),
                        delta.min(),
                        delta.max(),
                        np.isfinite(e).sum(),
                        *summ(e[np.isfinite(e)]),
                    ]
                )
            for j, tag in enumerate(TAGS):
                for mode in ["finite", "passing"]:
                    measures = [
                        m[j]
                        for ok, v, c, m in sub
                        if (mode == "finite" or ok) and np.isfinite(m[j][0])
                    ]
                    rms = np.array([p[0] for p in measures])
                    peak = np.array([p[1] for p in measures])
                    counts = Counter(GROUP[int(p[2])] for p in measures)
                    idx = [
                        i
                        for i, (ok, v, c, m) in enumerate(sub)
                        if (mode == "finite" or ok) and np.isfinite(m[j][0])
                    ]
                    worst = idx[int(peak.argmax())] if len(peak) else None
                    rows.append(
                        [
                            law,
                            k,
                            prefix,
                            mode,
                            tag,
                            len(rms),
                            (first[:, 0] < len(TAG)).sum(),
                            (first[:, 1] <= 0).sum(),
                            (first[:, 2] <= 0).sum(),
                            *summ(rms),
                            *summ(peak),
                            worst,
                            *((counts.most_common(1)[0]) if counts else (None, None)),
                        ]
                    )
    labels = "min q05 median q95 max"
    save(
        PREFIX + "sensitivity_edges",
        "law box n system anion net group solid error signs gates solids net_min net_max finite "
        + labels,
        members,
    )
    save(
        PREFIX + "sensitivity_summary",
        "law box n mode panel usable unbracketed concave negative_entropy "
        + " ".join(z + "_" + q for z in ("rms", "peak") for q in labels.split())
        + " worst_case usual_worst frequency",
        rows,
    )


def cases_expanded(cases):
    for k, j, r in cases:
        yield k, j, *r


if __name__ == "__main__":
    trial()

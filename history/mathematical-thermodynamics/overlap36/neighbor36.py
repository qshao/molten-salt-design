"""Discrete orientation entropy for one additional shell contact."""

from functools import lru_cache
from itertools import product
import os
import multiprocessing as mp
from dataclasses import dataclass
import numpy as np
from scipy.optimize import brentq
from ladder35 import ANIONS, save, R
from rubidium36 import polar, drives, mixed
from smooth36 import activate
from audit36 import DATA, LAWS, KEY, MASKS
from compatible36 import potential, curvature
from ten36 import BINARY, VALID, EXTRA, stats, COLUMNS
from selection36 import folds, GRID
from fullbound36 import band, ORDER
from third36 import vapor


@dataclass(frozen=True)
class Neighbor:
    parent: str
    rule: str = "off"
    length: str = "length"
    modes: int = 0

    @property
    def key(self):
        return f"{self.parent}_{self.rule}_{self.length}_{self.modes}"

    def __call__(self, s, a, x, t):
        return LAWS[self.parent](s, a, x, t) + R * t * change(self, s, a, x)[0]


def matrix(d, k, b, A, p, tm, h, law):
    rt = 0.5 * R * (tm[:, None] + tm[None, :])
    field = 6 * p / (1 - 0.5 * (b[:, None] + b[None, :]))
    lock = activate(np.maximum(field - A, 0.0) / rt, 12)
    high = activate(p / rt, 12)
    work = activate(2 * A / (h[:, None] + h[None, :]), 12)
    value = {
        "length": np.log(d),
        "spring": -0.5 * np.log(k),
        "feedback": 0.5 * np.log(b),
    }[law.length]
    delta = value[None, :] - value[:, None]
    z = 2 * lock - 1
    gate = {
        "off": 0.0,
        "always": 1.0,
        "weak": (1 - work) * (1 - high),
        "high": high,
        "lock": high * lock,
        "mobile": high * (1 - lock),
        "coherent": work,
        "joint": work * (1 - high),
        "competition": z * high,
        "contrast": 2 * high - 1,
        "entropy": 2 * work - 1,
        "residual": z,
        "polarity": (field - A) / (field + A + rt),
    }[law.rule]
    return law.modes * delta * gate


@lru_cache(20000)
def coeff(law, s, a, r=0.0):
    return matrix(*polar(s, a, r), law)


def change(law, s, a, x, r=0.0):
    x = np.asarray(x)
    J = coeff(law, s, a, r)
    w = J @ x
    g = x**2 @ w
    mu = 2 * x * w + x**2 @ J - 2 * g
    v = x[:, None] * J
    H = 2 * (np.diag(w) + v + v.T)
    return mu, g, H


def phase(law, s, a, x, r=0.0):
    from dataclasses import replace

    par = replace(LAWS[law.parent], shift=r)
    dm = potential(par, s, a, x)[0]
    ds = change(law, s, a, x, r)[0]

    def check(t):
        mu = mixed(s, a, x, t, "S", r, full=False)[0] + dm + R * t * ds
        return max((v, k) for k, v in drives(s, a, mu, t).items())

    if check(260.0)[0] < 0.0 or check(1550.0)[0] > 0.0:
        return np.nan, "unbracketed"
    t = brentq(lambda v: check(v)[0], 260.0, 1550.0, xtol=1e-8)
    return t, check(t)[1]


def library():
    for p in ("C1", "C3", "S"):
        yield Neighbor(p)
        for k, d, n in product(
            (
                "always",
                "weak",
                "high",
                "lock",
                "mobile",
                "coherent",
                "joint",
                "competition",
                "contrast",
                "entropy",
                "residual",
                "polarity",
            ),
            ("spring", "length", "feedback"),
            (-3, -1, 1, 3),
        ):
            yield Neighbor(p, k, d, n)


LIB = list(library())
NAMES = [q.key for q in LIB]
INDEX = np.flatnonzero(BINARY)
STRESS = [
    "binary",
    "combined",
    "all_variants",
    "curve",
    "anchor",
    "curve_F",
    "curve_Cl",
    "transfer",
    "section_S5",
    "triple",
    "quad",
    "INL",
    "rb_other",
    "kang_heat",
    "kang_cool",
]
GROUP = {**MASKS, "binary": BINARY, "combined": VALID, "all_variants": EXTRA}


def evaluate(law):
    err = []
    for i in INDEX:
        q = DATA[i]
        err.append(phase(law, q.s, q.a, np.array(q.x))[0] - q.target)
    par = LAWS[law.parent]
    v = []
    for s, a, x, t in GRID:
        H = potential(par, s, a, x, True)[2] + R * t * change(law, s, a, x)[2]
        v.append(curvature(par, s, a, x, t, H))
    return law.key, min(v), int(min(v) > 0), vapor(law), np.array(err)


def objective(E, mask):
    keys = KEY[mask]
    z = abs(E[:, mask])
    z[~np.isfinite(z)] = np.inf
    aggregate = np.stack([np.max(z[:, keys == k], axis=1) for k in np.unique(keys)])
    peak = z.max(1)
    failed = (z >= 10).sum(1)
    fail_sys = (aggregate >= 10).sum(0)
    rms = np.sqrt(
        np.mean(
            [np.mean(z[:, keys == k] ** 2, axis=1) for k in np.unique(keys)], axis=0
        )
    )
    return np.array([peak, failed, fail_sys, rms]).T


PLANS = {"peak": [0, 1, 3], "count": [1, 0, 3], "systems": [2, 0, 1, 3], "rms": [3, 0]}


def rank(obj, valid, plan):
    return min(np.flatnonzero(valid), key=lambda j: tuple(obj[j, PLANS[plan]]))


def selection(E, valid):
    records = []
    held = []
    combined = []
    choices = set()
    for plan in PLANS:
        preds = {
            test: np.zeros(E.shape[1]) for test in ["full", "pair", "anion", "cation"]
        }
        for test, k, drop in folds():
            tr = BINARY & ~drop
            te = (BINARY & drop) if test != "full" else BINARY
            obj = objective(E, tr)
            j = rank(obj, valid, plan)
            if test == "full":
                choices.add(j)
            e = E[j]
            row = preds[test]
            mask = (
                te
                if test != "cation"
                else te & ((abs(e) >= abs(row)) | ~np.isfinite(e))
            )
            row[mask] = e[mask]
            records.append([plan, test, k, NAMES[j], *obj[j], *stats(e, te)])
        for test, e in preds.items():
            for tag in ["binary", "curve", "anchor"]:
                held.append([plan, test, tag, *stats(e, GROUP[tag])])
        # Deliberately use the labels for a nontransferable upper limit.
        z = np.zeros(E.shape[1])
        for k in np.unique(KEY[BINARY]):
            m = BINARY & (KEY == k)
            obj = objective(E, m)
            j = rank(obj, valid, plan)
            z[m] = E[j, m]
            combined.append([plan, k, NAMES[j], *stats(E[j], m)])
        held.append([plan, "oracle", "binary", *stats(z, BINARY)])
    save(
        "neighbor_folds",
        "plan test held choice train_peak train_fail train_incomplete train_rms "
        + COLUMNS,
        records,
    )
    save("neighbor_transfer", "plan test tag " + COLUMNS, held)
    save("neighbor_local", "plan key choice " + COLUMNS, combined)
    return sorted(choices)


def replay(chosen):
    data = []
    points = []
    probes = []
    for j in chosen:
        law = LIB[j]
        err = np.full(len(DATA), np.nan)
        for i in np.flatnonzero(EXTRA):
            q = DATA[i]
            t, k = phase(law, q.s, q.a, np.array(q.x))
            err[i] = t - q.target
            points.append(
                [law.key, i, q.s, q.a, q.tag, t, k, err[i], int(abs(err[i]) < 10)]
            )
        for key in STRESS:
            data.append([law.key, key, *stats(err, GROUP[key])])
        for k in np.unique(KEY[BINARY]):
            data.append([law.key, k, *stats(err, BINARY & (KEY == k))])
        for a in ANIONS:
            for lo, hi, step in [
                (450, 600, 10),
                (600, 750, 15),
                (750, 1150, 20),
                (1150, 1500, 25),
            ]:
                for t in range(lo, hi, step):
                    probes.append((law, a, t, min(hi, t + step)))
    save("neighbor_points", "law id s a tag predicted solid error under10", points)
    save("neighbor_hold", "law group " + COLUMNS, data)
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        rows = pool.map(proof, probes)
    save(
        "neighbor_certificate",
        "law a lo hi fraction pass margin depth boxes calls failed_cone",
        rows,
    )


def proof(job):
    law, a, t0, t1 = job
    for level in (0.15, 0.01):
        outcome = band(
            LAWS[law.parent],
            a,
            t0,
            t1,
            level,
            max_boxes=1500,
            signed=coeff(law, ORDER, a),
        )
        if outcome[0]:
            break
    return [law.key, a, t0, t1, level, *outcome]


def main():
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        out = pool.map(evaluate, LIB, chunksize=2)
    E = np.full((len(LIB), len(DATA)), np.nan)
    E[:, INDEX] = [q[-1] for q in out]
    eligible = np.array([bool(q[2]) for q in out])
    obj = objective(E, BINARY)
    heads = "law curvature stable pressure peak failed incomplete rms"
    save("neighbor_scores", heads, [[*q[:-1], *z] for q, z in zip(out, obj)])
    save(
        "neighbor_matrix",
        "law " + " ".join("r" + str(i) for i in INDEX),
        [[q[0], *q[-1]] for q in out],
    )
    choices = selection(E, eligible)
    print("choices", [NAMES[k] for k in choices], flush=True)
    replay(choices)


if __name__ == "__main__":
    main()

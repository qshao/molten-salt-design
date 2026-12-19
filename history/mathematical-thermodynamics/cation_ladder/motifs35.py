"""General ordered-cell partition, pair bound and a three-unit alternative."""

from functools import lru_cache
from itertools import product
import numpy as np
from scipy.optimize import brentq
from ladder35 import (
    features,
    composition,
    PHASES,
    read,
    save,
    name,
    RULES,
    R,
    fusion,
)
from search35 import choose, metrics


@lru_cache(None)
def sites(n, m):
    tuples = np.array(list(product(range(m), repeat=n)))
    return tuples, np.eye(m)[tuples].sum(1)


@lru_cache(None)
def energies(s, a, rule, n, z):
    from ladder35 import coupling

    order, counts = sites(n, len(s))
    w = coupling(s, a, rule)
    u = np.einsum("ri,ij,rj->r", counts, w, counts) / (2 * (n - 1))
    if rule[0] == "cluster":
        u -= counts @ features(s, a)[0] / z
    return counts, u, np.argmax(counts, axis=0)


def cell(s, a, x, t, rule, n=3, z=6):
    x = np.asarray(x, float)
    if (
        n < 2
        or len(x) != len(s)
        or np.any(x <= 0)
        or abs(x.sum() - 1) > 1.0e-10
        or t <= 0
    ):
        raise ValueError("use a positive temperature and active mole fractions")
    counts, u, pure = energies(s, a, rule, n, z)
    rt = R * t
    if rule[0] == "cluster":
        odds = -u / rt - np.log(z - 1)
        logz = np.logaddexp(0.0, odds)
        prob = np.exp(odds - logz)
    else:
        logz = -u / rt
        prob = np.ones_like(logz) if rule[0] == "direct" else np.zeros_like(logz)
    ln = logz - counts @ logz[pure] / n
    y = np.log(x)
    y -= np.logaddexp.reduce(ln + counts @ y) / n
    for _ in range(100):
        p = np.exp(ln + counts @ y)
        row = p @ counts / n
        if np.max(abs(row - x)) < 3.0e-13:
            break
        hess = (counts.T * p) @ counts / n
        step = np.linalg.solve(hess, row - x)
        alpha = min(1.0, 4.0 / max(4.0, np.max(abs(counts @ step))))
        # Damped Newton on sum P / n - x dot y
        while np.max(abs(row - x)) > 1e-7 and (
            np.expm1(-alpha * (counts @ step)) @ p / n + alpha * (x @ step) > 0
        ):
            alpha *= 0.5
            if alpha < 1.0e-10:
                raise ArithmeticError("failed descent")
        y -= alpha * step
    else:
        raise ArithmeticError("unbalanced composition")
    mu = rt * y
    h = prob * u
    he = (p @ h - h[pure] @ x) / n
    return (
        mu,
        mu @ x - rt * (np.log(x) @ x),
        he,
        p,
        (prob @ p if rule[0] == "cluster" else 0.0),
    )


def root(s, a, x, rule, n=3):
    def drive(t):
        return fusion(s, a, t) + cell(s, a, x, t, rule, n)[0]

    lo = 350.0
    while drive(lo).max() < 0 and lo > 150.0:
        lo -= 50.0
    t = brentq(lambda u: drive(u).max(), lo, 1650.0, xtol=1e-7)
    return t, s[drive(t).argmax()]


def limits():
    rows = []
    for q in PHASES:
        x = composition(q)
        i = x.argmax()
        s, a = q["system"], q["anion"]
        t = float(q["T_K"])
        for n in (2, 3):
            lower = max(0, n * x[i] - n + 1)
            if lower <= 0:
                continue
            for cp in (False, True):

                def bound(u):
                    return fusion(s, a, u, cp)[i] + R * u * np.log(lower) / n

                floor = brentq(bound, 100.0, 1600.0)
                rows.append(
                    [
                        s,
                        a,
                        q["source"],
                        n,
                        int(cp),
                        s[i],
                        x[i],
                        lower,
                        t,
                        bound(t),
                        floor,
                        floor - t,
                    ]
                )
    save(
        "bounds",
        "system anion locator units deltaCp majority x lower observed min_drive floor gap",
        rows,
    )


def compare():
    rows = []
    scores = []
    folds = []
    data = PHASES[:20]
    systems = np.array([q["system"] for q in data])
    host = np.array([q["anion"] for q in data])
    train = np.array([len(k) == 2 for k in systems])
    for n in (2, 3):
        err = []
        for rule in RULES:
            v = []
            for q in data:
                s, a = q["system"], q["anion"]
                x = composition(q)
                t, solid = root(s, a, x, rule, n)
                y = float(q["T_K"])
                v.append(t - y)
                rows.append([n, name(rule), s, a, q["source"], y, t, t - y, solid])
            err.append(v)
        err = np.array(err)
        selected = choose(err, train)
        for j, rule in enumerate(RULES):
            scores.append(
                [
                    n,
                    name(rule),
                    int(j == selected),
                    *metrics(err[j, :12]),
                    *metrics(err[j, 12:19]),
                    err[j, 19],
                ]
            )
        for split, group in [("pair", systems), ("anion", host)]:
            pred = np.zeros(len(data))
            for k in np.unique(group[train]):
                test = train & (group == k)
                j = choose(err, train & ~test)
                pred[test] = err[j, test]
                folds.append([n, split, k, name(RULES[j]), *metrics(err[j, test])])
            folds.append([n, split, "all", "pooled", *metrics(pred[train])])
    save(
        "motifs",
        "units rule system anion locator observed predicted error primary",
        rows,
    )
    save(
        "motif_scores",
        "units rule selected pair_rms pair_max triple_rms triple_max quad_error",
        scores,
    )
    save("motif_folds", "units split block rule rms peak", folds)


def heat3():
    result = []
    for a in ["F", "Cl"]:
        inputs = read("fluoride_heat" if a == "F" else "drop", "inputs")
        for rule in RULES:
            errors = []
            scaled = []
            for q in inputs:
                x = float(q["xLi"])
                if a == "Cl":
                    x /= x + float(q["xK"])
                h = cell("LK", a, [x, 1 - x], float(q["T"]), rule)[2]
                errors.append(h - float(q["H"]))
                if np.isfinite(float(q["width"])):
                    scaled.append(errors[-1] / float(q["width"]))
            result.append(
                [
                    a,
                    name(rule),
                    len(errors),
                    *metrics(np.array(errors)),
                    len(scaled),
                    sum(abs(v) <= 1 for v in scaled),
                ]
            )
    save("heat3", "anion rule n rms peak widths inside", result)


if __name__ == "__main__":
    limits()
    compare()
    heat3()

"""Necessary half-spaces. Duals act on trial inequalities, never on model parameters."""

import numpy as np
from dataclasses import replace
from scipy.optimize import linprog
from gates30 import (
    X,
    Y,
    V,
    N,
    BG,
    TEST,
    MAIN,
    solidcases,
    scenario,
    pure_plane,
    mixture,
    U,
    T,
    feed,
    laws,
    correction,
    HI,
    LO,
    label,
    save,
)
from separation import REFS, FAMILY, support


def trials():
    # Nearby displacements along the two independent ternary directions,
    # and Na insertions at unchanged or displaced ternary ratios.
    a, b, c = np.eye(4)[[0, 2, 3]]
    points = [X, Y, V]
    for v in [np.zeros(4), a - c, b - c, a - b, c - a, c - b, b - a]:
        for z in (0.0, 0.035, 0.10):
            y = (1 - z) * (X + 0.08 * v) + z * N
            if not any(np.allclose(x, y) for x in points):
                points.append(y)
    return np.array(points)


def evaluate(t, high, points):
    m = []
    names = []
    for model in laws():
        for proj in ("kohler", "muggianu"):
            if model is None and proj != "kohler":
                continue
            v = np.array([correction(model, x, t, proj)[0][0] for x in points])
            b = np.array([correction(model, X, h, proj)[0][0] for h in high])
            mu = correction(model, feed(U), T, proj)[1][-1]
            for bg in BG:
                names.append((label(model), proj, bg))
                m.append(np.r_[v, b, mu])
    shift = np.array(m)

    def values(c):
        return np.r_[
            mixture(c, points, t),
            [mixture(c, X, h) for h in high],
            c.model.build(feed(U)).partials(T)[0, -1],
        ]

    base = {k: values(c) for k, c in BG.items()}
    new = shift + np.array([base[key] for _, _, key in names])
    earlier = FAMILY | REFS
    old = [values(q.crust("LNKC")) for q in earlier.values()]
    return names + [(k, "prior", "prior") for k in earlier], np.vstack([new, old])


def separate(v, s, d):
    # Max over the Cartesian product = sum of maxima. Scale by L1 norm of
    # the trial weights for comparability. No independence assumption needed
    # when using this as an upper bound on a subset.
    parts = [v, s, d]
    n = v.shape[1]
    blocks = [
        np.c_[a, -np.tile(np.eye(3)[i], (len(a), 1))] for i, a in enumerate(parts)
    ]
    mat = np.vstack(blocks)
    r = linprog(
        np.r_[np.zeros(n), np.ones(3)],
        A_ub=mat,
        b_ub=np.zeros(len(mat)),
        A_eq=[np.r_[np.ones(n), np.zeros(3)]],
        b_eq=[1],
        bounds=[(0, None)] * n + [(None, None)] * 3,
    )
    assert r.success
    w = np.maximum(r.x[:n], 0)
    w[w < 1.0e-9] = 0
    w /= w.sum()
    return w


def certificates(t, high, points, names, data):
    side = [v for v in solidcases(t) if v[2] != "absent"]
    delta, eps = scenario(points, t)
    rows = []
    weights = []
    cases = []
    for i, h in enumerate(high):
        if h < t:
            continue
        ix = len(points) + i
        shift = scenario(X[None, :], h)[0][0]
        boundaries = []
        for ref, mid, ss, off, *_ in side:
            c = replace(MAIN, reference=ref, middle=mid).crust("LNKC")
            boundaries.append(np.r_[points @ off, -pure_plane(c, h), HI, -LO])
        sides = np.array(boundaries)
        base = BG["trace"]
        center = np.r_[points @ support(base, t)[0], -pure_plane(base, h), HI, -LO]
        ds = np.column_stack([delta.T, -shift, -eps, eps])
        a = np.column_stack(
            [data[:, : len(points)], -data[:, ix], -data[:, -1], data[:, -1]]
        )
        for j, (law, proj, bg) in enumerate(names):
            if bg == "prior":
                continue
            # Upper bound on smallest individual gap under the same archived
            # scenario and the same crystal standards, conditional on pressure.
            valid = (data[j, -1] + eps >= LO) & (data[j, -1] + eps <= HI)
            if not valid.any():
                continue
            vals = a[j, :-2] + ds[valid, :-2]
            best = max((vals + s[:-2]).min(1).max() for s in sides)
            cases.append([t, h, law, proj, bg, valid.sum(), best])
        for group, idx in {
            "balanced": [
                j
                for j, (k, p, b) in enumerate(names)
                if b != "prior" and "free" not in k
            ],
            "new": [j for j, (k, p, b) in enumerate(names) if b != "prior"],
            "union": list(range(len(names))),
        }.items():
            for solids, sg in [("central", center[None, :]), ("all", sides)]:
                for gas in [0, 1]:
                    count = len(points) + 1 + 2 * gas
                    w = np.zeros(a.shape[1])
                    w[:count] = separate(a[idx, :count], sg[:, :count], ds[:, :count])
                    lim = a[idx] @ w
                    upper = lim.max() + (sg @ w).max() + (ds @ w).max()
                    j = idx[lim.argmax()]
                    key = [t, h, group, solids, gas]
                    rows.append([*key, len(idx), upper, *names[j], w[-3], w[-2], w[-1]])
                    for index, x in enumerate(points):
                        if w[index] > 0:
                            weights.append([*key, index, *x, w[index]])
    return rows, weights, cases


def main():
    points = trials()
    r, w, c = [], [], []
    for t, high in [(TEST, [661.2, 666.2, 671.2]), (651.75, [661.2])]:
        print(t, flush=True)
        names, data = evaluate(t, high, points)
        a, b, d = certificates(t, high, points, names, data)
        r.extend(a)
        w.extend(b)
        c.extend(d)
    save(
        "certificate",
        "T high group solids gas laws upper law projection bg w_face w_high_mu w_low_mu",
        r,
    )
    save("weights", "T high group solids gas id L N K C weight", w)
    save("individual", "T high law projection bg paths best", c)


if __name__ == "__main__":
    main()

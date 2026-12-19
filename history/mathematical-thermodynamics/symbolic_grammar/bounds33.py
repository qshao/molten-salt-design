"""A Cartesian product of discrete expression choices. Dual weights apply to
necessary phase inequalities only. No coefficient of a liquid model is varied."""

import numpy as np
from scipy.optimize import linprog
from grammar33 import MAIN, FEED, SYS, TREES, read, save, network
from screen33 import correction_array
from audit30 import X, V, HOT, vector, standards, shifts
from gates30 import HI, LO


def contributions(f, t, h, b):
    def mu(x, temp):
        return (
            correction_array(f, x)
            * np.array([e.energy(f, temp)[0] for e in TREES])[:, None]
        )

    li, _, k, c = mu(X, h).T
    _, n, bk, _ = mu(HOT, b).T
    return np.column_stack(
        [mu(V, t) @ V, -li, -k, -0.5 * (li + c), -n, -bk, -mu(FEED, 900)[:, 3]]
    )


def blocks(t, h, b=732.5):
    v = vector(MAIN.crust("LNKC").model, t, h, b)
    parts = [contributions(f, t, h, b) for f in range(3)]
    sample = (213, 149, 214)
    u = vector(network(sample).crust("LNKC").model, t, h, b)
    np.testing.assert_allclose(
        u, v + sum(a[i] for a, i in zip(parts, sample, strict=True)), atol=1.0e-7
    )
    s = standards(t, h, b)
    s[:, -1] += HI
    d = shifts(t, h, b)

    def both(a):
        return np.column_stack([a, -a[:, -1]])

    return [
        both(v[None, :]),
        *map(both, parts),
        np.column_stack([s, np.full(len(s), -LO)]),
        both(d),
    ]


def separate(parts, n):
    k = len(parts)
    a = np.vstack(
        [
            np.c_[u[:, :n], -np.tile(np.eye(k)[j], (len(u), 1))]
            for j, u in enumerate(parts)
        ]
    )
    res = linprog(
        np.r_[np.zeros(n), np.ones(k)],
        A_ub=a,
        b_ub=np.zeros(len(a)),
        A_eq=[np.r_[np.ones(n), np.zeros(k)]],
        b_eq=[1],
        bounds=[(0, None)] * n + [(None, None)] * k,
    )
    assert res.success
    w = np.round(np.maximum(res.x[:n], 0), 6)
    w = w / w.sum()
    return np.r_[w, np.zeros(max(0, 8 - n))]


def main():
    out = []
    phys = read("physics")
    for t, h in [(651.75, 671.2), (659.15, 661.2), (645.45, 666.2)]:
        base = blocks(t, h)
        for name in ("all", "stable", "selected"):
            parts = base.copy()
            for j, s in enumerate(SYS):
                if name == "stable":
                    ids = [
                        int(q["id"])
                        for q in phys
                        if q["system"] == s and int(q["stable"])
                    ]
                    parts[j + 1] = parts[j + 1][ids]
                if name == "selected":
                    ids = [
                        int(q[s])
                        for q in read("folds")
                        if q["method"] == "tree_full" and q["cut"] == "S5"
                    ]
                    parts[j + 1] = parts[j + 1][ids]
            count = int(np.prod([len(u) for u in parts[1:4]]))
            for n in (4, 6, 8):
                w = separate(parts, n)
                values = [(u @ w).max() for u in parts]
                out.append([t, h, name, count, n, sum(values), *w, *values])
    save(
        "bounds",
        "low upper scope combinations constraints bound V Li K LC hotN hotK upperCs lowerCs background LNC LKC NKC solid paths",
        out,
    )


def extended(t, h):
    from separation import solidcases
    from audit30 import batch, CENTER

    # Additional trial liquids available to the solid bath. A single negative
    # cost invalidates its stability even when the other trial costs pass.
    points = np.array(
        [
            (1 - y) * np.array([a, 0, 1 - a - c, c]) + y * np.eye(4)[1]
            for a in [0.38, 0.455, 0.53]
            for c in [0.17, 0.245, 0.32]
            for y in [0.0, 0.035, 0.07, 0.105]
        ]
    )
    parts = blocks(t, h)
    liquid = MAIN.crust("LNKC").model
    from grammar33 import R

    g = liquid.build(points).bulk(t)[0] + R * t * np.sum(
        points * np.log(np.where(points > 0, points, 1)), axis=-1
    )
    extra = [g[None, :]]
    for f in range(3):
        coeff = (correction_array(f, points) * points).sum(-1)
        extra.append(coeff * np.array([e.energy(f, t)[0] for e in TREES])[:, None])
    s = np.array([r[3] for r in solidcases(t) if r[2] != "absent"])
    extra.append(s @ points.T)
    batch_model = batch(MAIN, "LNKC").model
    d = np.stack(
        [
            batch_model.build(np.tile(x, (441, 1))).bulk(np.full(441, t))[0]
            for x in points
        ],
        axis=1,
    )
    np.testing.assert_allclose(d[CENTER], liquid.build(points).bulk(t)[0], atol=1.0e-6)
    extra.append(d - d[CENTER])
    return points, [np.column_stack([p, a]) for p, a in zip(parts, extra, strict=True)]


def test_extended():
    rows = []
    witness = []
    for t, h in [(651.75, 671.2), (659.15, 661.2), (645.45, 666.2)]:
        x, p = extended(t, h)
        for n in (4, 6, 8):
            idx = [*range(n), *range(8, 8 + len(x))]
            matrices = [a[:, idx] for a in p]
            w = separate(matrices, len(idx))
            vals = [(a @ w).max() for a in matrices]
            rows.append([t, h, n, sum(vals), *vals])
            for j, k in enumerate(idx):
                if w[j]:
                    key = (
                        ["V", "Li", "K", "LC", "hotN", "hotK", "upperCs", "lowerCs"][k]
                        if k < 8
                        else "trial"
                    )
                    composition = V if k == 0 else x[k - 8] if k >= 8 else [None] * 4
                    witness.append([t, h, n, key, *composition, w[j]])
    save(
        "extended",
        "low upper constraints bound background LNC LKC NKC solid paths",
        rows,
    )
    save("witness", "low upper constraints term L N K C weight", witness)


def discrete(parts):
    """Exact maximum of the minimum margin. Prune only by an optimistic
    componentwise or weighted bound on the remaining independent blocks."""
    a, b, c, d, s, u = parts
    best = -np.inf
    winner = None
    trials = 0

    def ordered(m, upper=None):
        scores = np.min(m, axis=-1)
        if upper is not None:
            scores = np.minimum(scores, upper)
        flat = scores.ravel()
        ix = np.flatnonzero(flat > best)
        for i in ix[np.argsort(-flat[ix])]:
            if scores.ravel()[i] <= best:
                break
            yield np.unravel_index(i, scores.shape)

    off = u.max(0)
    z = a + b[:, None, :] + c[None, :, :]
    n = z.shape[2]
    w = separate(parts, n)[:n]
    upper = z @ w + (d @ w).max() + (s @ w).max() + (u @ w).max()
    for i, j in ordered(z + s.max(0) + d.max(0) + off, upper):
        y = z[i, j] + s[:, None, :] + d[None, :, :]
        for k, idx in ordered(y + off, y @ w + (u @ w).max()):
            trials += 1
            v = y[k, idx] + u
            m = v.min(1).argmax()
            score = v[m].min()
            if score > best:
                best = score
                winner = [i, j, idx, k, m, *v[m]]
    return [best, trials, *winner]


def certificates():
    a, b, c, d, s, u = blocks(651.75, 671.2)
    valid = [
        [
            int(q["id"])
            for q in read("physics")
            if q["system"] == sys and q["stable"] == "1"
        ]
        for sys in SYS
    ]
    rows = []
    for j in valid[1]:
        parts = [a + c[j], b[valid[0]], d[valid[2]], s, u]
        w = separate(parts, 8)
        maxima = [float((q @ w).max()) for q in parts]
        rows.append([j, sum(maxima), *w, *maxima])
    save(
        "certificates",
        "LKC bound V Li K LC hotN hotK upperCs lowerCs fixed LNC NKC solid paths",
        rows,
    )


def discrete_run():
    from audit30 import infer

    out = []
    for t, h in [(651.75, 671.2), (659.15, 661.2), (645.45, 666.2)]:
        parts = blocks(t, h)
        for gas, mult in [("piecewise", 2), ("piecewise", 0), ("thesis", 0)]:
            p = [a.copy() for a in parts]
            p[4][:, -2:] = [infer(0.538, gas, mult)[2], -infer(0.502, gas, mult)[2]]
            out.append([t, h, gas, mult, *discrete(p)])
            print(out[-1][:6], flush=True)
        out.append([t, h, "none", 0, *discrete([a[:, :6] for a in parts]), None, None])
    save(
        "discrete",
        "low upper gas mult best evaluated LNC LKC NKC solid path V Li K LC hotN hotK upperCs lowerCs",
        out,
    )


if __name__ == "__main__":
    main()
    test_extended()
    certificates()
    discrete_run()

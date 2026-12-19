"""Liquidus information as extra linear necessary conditions on a common potential."""

import numpy as np
from base29 import save, R
from separation import FAMILY, REFS, MAIN, matrix, dual, batch, N, CENTER
from vapor28 import feed, infer
from phase_reference import fusion


def hot(k, x, t):
    # Use only pure solids and the stoichiometric double salt, valid under
    # every listed substitution convention. No equilibrium solution assumed.
    x = np.array(x)
    c = MAIN.crust(k)
    n = len(x)
    S = np.vstack([np.eye(n), 0.5 * (np.eye(n)[0] + np.eye(n)[-1])])
    F = np.array([fusion(j, t, "SP")[0] for j in c.model.ids] + [c.standard(t)[2, 0]])

    def get(m, y, u):
        return -(m.build(y).partials(u)[0] + R * t * np.log(y)) @ S.T - F

    D = np.column_stack([get(q.crust(k).model, x, t) for q in (FAMILY | REFS).values()])
    y = np.tile(x, (N, 1))
    v = get(batch(MAIN, k).model, y, np.full(N, t)).T
    np.testing.assert_allclose(v[:, CENTER], D[:, 0], atol=1e-5)
    return D, v - v[:, CENTER, None], [f"{k}_{tag}_{t}" for tag in [*k, "LC"]]


def joined(t, mat, w, extras):
    x, names, d, m, de, ep, off = mat
    L = infer(0.538)[2]
    D = np.vstack([d] + [h[0] for h in extras])
    E = np.vstack([de] + [h[1] for h in extras])
    labs = [f"low{i}" for i in range(len(d))] + [tag for h in extras for tag in h[2]]
    # Lift the three external controls with zero scenario term. Subtract
    # max scenario term only when verifying, never understate the bound.
    alpha, a = dual(D, m, E, ep, L)
    y = alpha[: len(d)] @ x
    v = alpha @ D - a * (m - L)
    u = alpha @ E - a * ep
    v[:68] += u.max()
    b = v.max()
    assert u.max() >= -1.0e-8
    if alpha[: len(d)].sum() > 1e-10:
        norm = alpha[: len(d)].sum()
    else:
        norm = 1.0
    nonzero = [
        [t, w, labs[i], alpha[i] / norm, *((list(x[i])) if i < len(d) else [""] * 4)]
        for i in np.flatnonzero(alpha)
    ]
    return [
        t,
        w,
        b / norm,
        a / norm,
        names[v.argmax()],
        u.argmax(),
        *(y / norm),
        len(nonzero),
    ], nonzero


def run():
    rows = []
    weights = []
    X = [0.455, 0.30, 0.245]
    hot10 = hot("LNKC", feed(0.1), 732.5)
    for t in [651.75, 658.4, 659.15, 661.55]:
        mat = matrix(t)
        for w in [-1, 0, 5, 10, 20, 30, 40, 50, 60, 80]:
            extras = [hot10]
            if w > 0:
                extras.append(hot("LKC", X, 661.2 + w))
            if w == -1:
                extras = [hot("LKC", X, 691.2)]
            v, z = joined(t, mat, w, extras)
            rows.append(v)
            weights += z
    save("joined", "T allowance upper a limiting id Li Na K Cs terms", rows)
    save("joined_weights", "T allowance label coefficient Li Na K Cs", weights)


if __name__ == "__main__":
    run()

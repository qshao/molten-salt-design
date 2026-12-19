"""Constructive existence test. The certificate has no predictive status."""

from screen import (
    S,
    A,
    R,
    E,
    ps,
    points,
    DATA,
    IDS,
    reference,
    NAMES,
    CAP,
    penalty,
    direction,
    costs,
)
import numpy as np
from scipy.optimize import root, linprog
from scipy.special import rel_entr, logsumexp, softmax
from itertools import combinations


def eutectic(t):
    def f(mu):
        return [ps.states(S, A, mu, t)[k][0] for k in NAMES]

    r = root(f, -costs(S, A, t)[0], tol=1e-12)
    states = ps.states(S, A, r.x, t)
    assert (
        max(abs(np.array(f(r.x)))) < 1e-7 and max(d[0] for d in states.values()) < 1e-7
    )
    solids = np.stack([states[k][1] for k in NAMES], axis=1)
    y = np.linalg.solve(solids, DATA[15].x)
    assert min(y) > 0
    return r.x, y


def build(t=851.2, c=0.65, phases=(1, 1, 0, 0, 0, 0), margin=9.5, ids=IDS):
    feeds = points(ids)
    # Unknowns are dimensionless tangent shifts at the selected points and a separation slack.
    m = ps.controls()["study38"]
    basis = np.eye(3 * len(ids) + 1)
    D = {i: basis[3 * j : 3 * j + 3] for j, i in enumerate(ids)}
    gap = basis[-1]
    rows = []

    def add(a, b):
        rows.append((a, b))

    for i, (x, temp) in feeds.items():
        add(-x @ D[i] + gap, 0)
        for j, (y, _) in feeds.items():
            if j != i:
                add(x @ (D[j] - D[i]) + gap, c * rel_entr(x, y).sum())
        # Sample the binary face, then separate its exact maximum.
        for j, k in combinations(range(3), 2):
            for u in np.linspace(0, 1, 17):
                z = u * E[j] + (1 - u) * E[k]
                add(z @ D[i] + gap, c * rel_entr(z, x).sum())
        if i == 15:
            val = eutectic(t)[0] / (R * t) - reference(m, x, t)
            for a, b in zip(D[15], val):
                add(a, b)
                add(-a, -b)
            continue
        for sign in (-1, 1):
            T = temp + sign * margin
            v = reference(m, x, T) + costs(S, A, T)[0] / (R * T)
            if sign < 0:
                k = phases[ids.index(i) - 1]
                u = [0, 0.03, 0.15][k]
                w = direction(k, u)
                add(-w @ D[i] + gap, w @ v - penalty(k, u, T))
            else:
                for k in range(3):
                    for u in np.linspace(0, CAP[k], 17) if k else [0.0]:
                        w = direction(k, u)
                        add(w @ D[i] + gap, penalty(k, u, T) - w @ v)
    for it in range(40):
        n = len(rows)
        a, b = zip(*rows)
        r = linprog(
            -gap,
            A_ub=np.array(a),
            b_ub=np.array(b),
            bounds=(None, None),
            method="highs",
            options={
                "primal_feasibility_tolerance": 1e-10,
                "dual_feasibility_tolerance": 1e-10,
            },
        )
        assert r.success
        z = r.x
        for i, (x, temp) in feeds.items():
            q = D[i] @ z
            for j, k in combinations(range(3), 2):
                ix = [j, k]
                v = np.log(x[ix]) + q[ix] / c
                if c * logsumexp(v) + z[-1] > 1e-9:
                    u = softmax(v) @ E[ix]
                    add(u @ D[i] + gap, c * rel_entr(u, x).sum())
            if i != 15:
                T = temp + margin
                v = reference(m, x, T) + costs(S, A, T)[0] / (R * T)
                states = ps.states(S, A, m(S, A, x, T) + R * T * q, T)
                for k in (1, 2):
                    drive, w = states[NAMES[k]]
                    if drive / (R * T) + z[-1] > 1e-9:
                        add(w @ D[i] + gap, penalty(k, w[k - 1], T) - w @ v)
        if len(rows) == n:
            return z[:-1].reshape((-1, 3)), z[-1]
    raise ArithmeticError("missing cuts")

"""Outer polytope for any admissible tangent plane at the tested feed.

Never differentiate the selector. Constrain the slope by its possible scalar
values elsewhere, stability and an optional upper bound on stiffness.
"""

import numpy as np
from scipy.spatial import HalfspaceIntersection
from scipy.optimize import linprog
from scipy.special import rel_entr
from itertools import combinations, product
from collections import Counter
from context42 import OUT, save, R, series, states, tables
from value42 import vector, endpoints


def samples(x):
    n = len(x)
    eye = np.eye(n)
    p = [*eye]
    # Intersections of rays with the faces, including opposite direction.
    for i in range(n):
        z = x.copy()
        z[i] = 0
        p.append(z / z.sum())
    for i, j in combinations(range(n), 2):
        a, b = eye[i], eye[j]
        p.extend(
            [f * a + (1 - f) * b for f in [0.02, 0.10, 0.25, 0.50, 0.75, 0.90, 0.98]]
        )
        p.extend([x + x[i] * (b - a), x + x[j] * (a - b)])
    if n == 2:
        p = eye
    else:
        for v in product(range(7), repeat=n):
            if sum(v) == 6:
                p.append(np.array(v) / 6)
    p = np.unique(np.array(p), axis=0)
    u = np.unique(np.r_[np.geomspace(0.0001, 0.1, 10), np.linspace(0.10, 1, 16)])
    z = (1 - u[:, None, None]) * x + u[:, None, None] * p
    z = np.maximum(z.reshape(-1, n), 0.0)
    return np.vstack([x, z / z.sum(1)[:, None]])


def planes(v, t, z, x, r, m, M):
    lo, hi = endpoints(*v, pairs=r)
    d = R * t * rel_entr(z, x).sum(1)
    if M == np.inf:
        return np.vstack([z, -x]), np.r_[hi - m * d, -lo[0]], lo[0], hi[0]
    return np.vstack([z, -z]), np.r_[hi - m * d, -lo + M * d], lo[0], hi[0]


def highest(s, a, t, A, b, W, x, lo, hi):
    """Maximize the convex solid support over the corners of a bounded polytope."""
    # Pure z and lower value at x bound each coordinate above and below.
    n = len(s)
    scales = np.linalg.norm(A, axis=1)
    # Compute an interior point. If the polytope is flat, expand every
    # half space by < 1e-3 J/mol and retry.
    fit = linprog(
        np.r_[np.zeros(n), -1.0],
        np.column_stack([A, scales]),
        b,
        bounds=(None, None),
        method="highs",
    )
    assert fit.success
    if fit.x[-1] < -1.0e-5:
        return dict(
            margin=-fit.x[-1],
            phase="incompatible",
            y="",
            distance=fit.x[-1],
            nvertices=0,
            mu="",
            violation=0.0,
            obstruction="curvature",
        )
    center = fit.x[:-1]
    expand = max(0.0, 0.0001 - fit.x[-1])
    b = b + scales * expand
    hh = HalfspaceIntersection(np.column_stack([A, A @ center - b]), np.zeros(n))
    V = hh.intersections + center
    violation = (
        float(np.max(A @ V.T - b[:, None]))
        if len(V) < 2000
        else max(np.max(A @ v - b) for v in V)
    )
    assert violation < 1.0e-4, (violation, len(V))

    def support(v):
        ss = states(s, a, v, t, W)
        label = max(ss, key=lambda k: ss[k][0])
        value, y = ss[label]
        return value, label, y, v

    value, k, y, mu = max((support(v) for v in V), key=lambda q: q[0])
    assert lo - 0.001 <= x @ mu <= hi + 0.001
    return dict(
        margin=-value,
        phase=k,
        y=vec(y),
        distance=fit.x[-1],
        nvertices=len(V),
        mu=vec(mu),
        violation=violation,
        obstruction="cold",
    )


def vec(u):
    return "/".join(f"{v:.12g}" for v in u)


def lowest(s, a, t, A, b, W, x, lo, hi):
    """Minimize a lower bound on the maximum solid drive by adding valid planes."""
    n = len(s)
    rows = []
    rhs = []

    def add(v):
        ss = states(s, a, v, t, W)
        for val, y in ss.values():
            rows.append(np.r_[y, -1.0])
            rhs.append(y @ v - val)
        k = max(ss, key=lambda k: ss[k][0])
        return ss[k][0], k, ss[k][1]

    add(np.zeros(n))
    mat = np.column_stack([A, np.zeros(len(A))])
    for it in range(32):
        fit = linprog(
            np.r_[np.zeros(n), 1.0],
            np.vstack([mat, rows]),
            np.r_[b, rhs],
            bounds=(None, None),
            method="highs",
        )
        if fit.status == 2:
            fit = linprog(
                np.r_[np.zeros(n), -1.0],
                np.column_stack([A, np.linalg.norm(A, axis=1)]),
                b,
                bounds=(None, None),
                method="highs",
            )
            assert fit.success and fit.x[-1] < 0
            return dict(
                margin=-fit.x[-1],
                phase="incompatible",
                y="",
                distance=fit.x[-1],
                nvertices=0,
                mu="",
                violation=0.0,
                obstruction="curvature",
            )
        assert fit.success, fit.message
        mu = fit.x[:-1]
        val, k, y = add(mu)
        if val - fit.fun < 1.0e-4 or fit.fun > 1 or val <= 0:
            break
    assert fit.fun <= val + 1.0e-4
    return dict(
        margin=fit.fun,
        phase=k,
        y=vec(y),
        distance=val - fit.fun,
        nvertices=it + 1,
        mu=vec(mu),
        violation=float(np.max(A @ mu - b)),
        obstruction="hot",
    )


def calculate(record):
    i, s, a, x, t = record
    out = []
    # For broad library, test all nominal points, including cases at which
    # the energy span alone may already rule out normalized mixtures.
    z = samples(x)
    for side, fun in [(-1, highest), (1, lowest)]:
        T = t + 10 * side
        v = vector(s, a, T, z)
        for pairs, m, M in [
            ("all", 0, np.inf),
            ("all", 0.2, np.inf),
            ("all", 0.2, 4.0),
            ("38", 0.2, np.inf),
            ("SP", 0.2, np.inf),
        ]:
            if len(x) == 2 and pairs != "all":
                continue
            A, b, lo, hi = planes(v, T, z, x, pairs, m, M)
            for W in (
                [2500, "collective"] if "K" in s and "R" in s and a == "F" else [2500]
            ):
                q = fun(s, a, T, A, b, W, x, lo, hi)
                out.append(
                    dict(
                        id=i,
                        system=s + "-" + a,
                        side=side,
                        T=T,
                        solid=W,
                        pairs=pairs,
                        m=m,
                        M=M,
                        lo=lo,
                        hi=hi,
                        planes=len(A),
                        **q,
                        excluded=int(q["margin"] > 0.01),
                    )
                )
    return out


if __name__ == "__main__":
    import multiprocessing as mp

    with mp.Pool(4) as p:
        rows = [r for q in p.imap(calculate, list(series()), chunksize=2) for r in q]
    save(OUT / "polytope.csv", rows)
    print(
        Counter(
            (r["pairs"], r["m"], r["M"], r["obstruction"])
            for r in rows
            if r["excluded"] and r["solid"] == 2500
        )
    )
    panel = {q[0] for q in tables()}
    for r in rows:
        if r["id"] in panel and r["excluded"]:
            print(
                r["id"], r["pairs"], r["m"], r["M"], r["phase"], round(r["margin"], 2)
            )

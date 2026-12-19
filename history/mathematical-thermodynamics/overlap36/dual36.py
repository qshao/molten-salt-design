"""Infeasibility witnesses, with rational cancellation of every unknown coefficient.

At t above a target, stability of one liquid at the reported composition requires
nonpositive precipitation drives. On the simplex lower curvature bounds constrain
a polynomial preserving every binary. Search only for *dual* nonnegative sums of
these necessary inequalities. No liquid parameters are estimated.
"""

from fractions import Fraction as Q
from itertools import product, combinations
from functools import lru_cache
import os
import multiprocessing as mp
import numpy as np
from scipy.optimize import linprog
from scipy.special import xlogy
from ladder35 import save, R
from audit36 import DATA, ALL
from solids36 import raw, trans, solutions, compound, HENRY
from rubidium36 import fusion, mixed
from compatible36 import state5, potential
from rubidium36 import state_args
from orientation36 import center

IDS = [12, 13, 14, 15, 16, 17, 18, 522, 523, 524]
METHODS = ["C1", "S", "SP", "C3", "Cinf"]


def vector(x):
    return "|".join(map(str, x))


def rational(x):
    return tuple(Q(str(float(i))).limit_denominator(10**6) for i in x)


def mixture(law, s, a, x, t):
    if isinstance(law, str):
        return mixed(s, a, x, t, law)
    return state5(law, s, a, x, t)


def costs(s, a, t):
    return np.array([fusion(a, t) if c == "R" else raw(c, a, t).item() for c in s])


def solids(s, a, t, n=50):
    """Solid energy relative to pure liquids, on a fixed rational grid."""
    f = costs(s, a, t)
    eye = np.eye(len(s))
    rt = R * t
    shift = max(0, trans(t)) if a == "Cl" else 0.0
    for i, c in enumerate(s):
        yield c, eye[i], -f[i] - (shift if c == "C" else 0.0)
    for left, right in combinations(s, 2):
        pair = left + right
        u, v = eye[s.index(left)], eye[s.index(right)]
        A = B = pen = 0.0
        if pair == "LC":
            y, h = compound(a, t, "mixed")
            yield "LC", y * u + (1 - y) * v, h
            continue
        if pair == "LR":
            h = -18811 + 14.093 * t if a == "F" else -13445 + 10.492 * t
            yield "LR", (u + v) / 2, h
            continue
        if pair in HENRY:
            if a == "Cl":
                solute, A, B = solutions(pair, t)
                cap = 1.0
            else:
                solute, pen, cap = HENRY[pair]
            if left != solute:
                u, v = v, u
        elif pair == "KR":
            A = 2500.0 if a == "F" else 1500.0
            cap = 1.0
        else:
            continue
        for y in sorted(
            set(
                [j / n for j in range(1, n) if j / n < cap] + ([cap] if cap < 1 else [])
            )
        ):
            z = y * u + (1 - y) * v
            w = rt * xlogy(z, z).sum() + y * pen + y * (1 - y) * (A + B * y) - z @ f
            yield pair + "_sol", z, w


def dome(name, s, a, t, x, y, gsolid):
    mask = y > 0
    yy = y[mask]
    ss = "".join(c for c, k in zip(s, mask) if k)
    if len(ss) == 1:
        ge = 0.0
    else:
        ge = mixture(ALL[name], ss, a, yy, t)[1]
    excess = ge + R * t * yy @ np.log(yy) - gsolid
    distance = R * t * yy @ np.log(yy / x[mask])
    return excess / distance, excess, distance


def upper():
    rows = []
    for i in IDS:
        q = DATA[i]
        s, a, x = q.s, q.a, np.array(q.x)
        for inc in (0.0, 10.0, 20.0):
            t = q.t + inc
            cols = list(solids(s, a, t, 200))
            for m in METHODS:
                mu = mixture(ALL[m], s, a, x, t)[0]
                calc = [
                    (
                        *dome(m, s, a, t, x, y, cost),
                        k,
                        vector(rational(y)),
                        y @ mu - cost,
                    )
                    for k, y, cost in cols
                ]
                z = max(calc)
                them = max(calc, key=lambda v: v[-1])
                r = [
                    m,
                    i,
                    s,
                    a,
                    q.source,
                    q.t,
                    inc,
                    t,
                    *z,
                    (z[1] - z[-1]) / z[2],
                    *them,
                ]
                rows.append(r)
    save(
        "dome",
        "law id s a source target extra T lower_M gap KL solid fractions drive actual_ratio active_M active_gap active_KL active_solid active_y active_drive",
        rows,
    )


def simplex(n):
    for i, j in combinations(range(1, n), 2):
        yield (Q(i, n), Q(j - i, n), Q(n - j, n))


def directions():
    for i, j in combinations(range(3), 2):
        y = np.zeros(3, int)
        y[i] = 1
        y[j] = -1
        yield tuple(map(int, y))
    for i in range(3):
        for k in (1, 2, 3):
            z = np.roll([4, -k, k - 4], i)
            yield tuple(map(int, z))


@lru_cache(None)
def powers(n):
    return tuple((i, j - i, n - j) for i, j in combinations(range(1, n), 2))


def kernel(m, s, a, t):
    if m == "SP":
        return None
    d, k, eta, w, terms, chi = state_args(s, a, "S")
    w = w + sum(center(t, *v, False) for v in terms) + R * t * chi
    return w, d, k, eta


def hessian(m, s, a, t, x, y, stuff):
    # y Hess(g_excess) y without projection. y is tangent.
    if m == "SP":
        # Exactly quartic along a line. Limit the step to keep all samples positive.
        from rubidium36 import assessment

        step = min(1 / 128, 0.2 * min(x) / (max(abs(y))))
        z = [assessment(s, a, x + i * step * y, t)[1] for i in range(-2, 3)]
        return (-z[0] + 16 * z[1] - 30 * z[2] + 16 * z[3] - z[4]) / (12 * step**2)
    w, d, k, eta = stuff
    u = k * (d - x @ (k * d) / (x @ k))
    return (
        y @ w @ y
        - eta * (u @ y) ** 2 / (k @ x)
        + y @ potential(ALL[m], s, a, x, True)[2] @ y
    )


def constraints(m, i, t, alpha, order=10):
    q = DATA[i]
    s, a, x = q.s, q.a, np.array(q.x)
    mu = mixture(ALL[m], s, a, x, t)[0]
    for k, y, g in solids(s, a, t):
        yield k, rational(x), rational(y), y @ mu - g
    stuff = kernel(m, s, a, t)
    for pt in simplex(order):
        x = np.array(pt, float)
        for d in directions():
            y = np.array(d, float)
            h = hessian(m, s, a, t, x, y, stuff)
            yield "curv", pt, d, -h - (1 - alpha) * R * t * (y * y / x).sum()


def monomial(n, k, x, v):
    """Exact partial derivative or negative second directional derivative."""
    p = powers(n)
    u = [b / a for a, b in zip(x, v)]
    out = []
    for a, b, c in p:
        g = x[0] ** a * x[1] ** b * x[2] ** c
        z = a * u[0] + b * u[1] + c * u[2]
        d = a * u[0] ** 2 + b * u[1] ** 2 + c * u[2] ** 2
        out.append(g * ((d - z * z) if k == "curv" else (z + 1 - n)))
    return out


def matrix(rows, n):
    ex = np.array(powers(n))
    x = np.array([q[1] for q in rows], float)
    v = np.array([q[2] for q in rows], float)
    u = v / x
    z = u @ ex.T
    c = np.array([q[0] == "curv" for q in rows])
    return np.prod(x[:, None, :] ** ex, axis=2) * np.where(
        c[:, None], u**2 @ ex.T - z * z, z + 1 - n
    )


def solve_exact(basis):
    # Solve equations in support weights with rational Gaussian elimination.
    B = [[a for a in row] + [Q(0)] for row in zip(*basis)]
    n = len(basis)
    B.append([Q(1)] * (n + 1))
    for j in range(n):
        k = next((i for i in range(j, len(B)) if B[i][j]), None)
        if k is None:
            return None
        B[k], B[j] = B[j], B[k]
        pivot = B[j][j]
        B[j] = [v / pivot for v in B[j]]
        for i in range(len(B)):
            if i != j and B[i][j]:
                z = B[i][j]
                B[i] = [v - z * u for v, u in zip(B[i], B[j])]
    if any(row[-1] for row in B[n:]):
        return None
    w = [row[-1] for row in B[:n]]
    return w if min(w) >= 0 else None


def certificate(rows, n):
    A = matrix(rows, n)
    b = np.array([q[-1] for q in rows])
    scale = np.array([0.02 if q[0] == "curv" else 1.0 for q in rows])
    B = A * scale[:, None]
    B = B / np.max(abs(B), axis=0)
    z = linprog(
        -b * scale / 1.0e3,
        A_eq=np.vstack([B.T, np.ones(len(b))]),
        b_eq=np.r_[np.zeros(B.shape[1]), 1.0],
        method="highs-ds",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
        },
    )
    if not z.success:
        return "no_dual", [], np.nan
    if z.fun >= -1.0e-8:
        return "inconclusive", [], np.nan
    active = np.flatnonzero(z.x > 1.0e-11)
    basis = [monomial(n, *rows[j][:3]) for j in active]
    weights = solve_exact(basis)
    if weights is None:
        return "unverified", [], np.nan
    used = [(rows[j], w) for j, w in zip(active, weights) if w > 0]
    norm = sum(w for r, w in used if r[0] != "curv")
    if not norm:
        return "curvature_only", [], np.nan
    used = [(r, w / norm) for r, w in used]
    gap = sum(r[-1] * float(w) for r, w in used)
    assert gap > 1.0e-5
    return "excluded", used, gap


def one(job):
    m, i, extra, alpha = job
    q = DATA[i]
    t = q.t + extra
    rows = list(constraints(m, i, t, alpha, 30 if i == 524 else 10))
    result = []
    proofs = []
    for n in range(3, 10):
        status, used, gap = certificate(rows, n)
        meta = [m, i, q.s, q.a, q.source, q.t, extra, t, alpha, n]
        result.append([*meta, status, gap, len(used)])
        if status == "excluded":
            for (label, x, v, d), w in used:
                proofs.append(
                    [*meta, label, vector(x), vector(v), d, str(w), d * float(w)]
                )
        elif status in ("inconclusive", "no_dual"):
            break
    return result, proofs


def main():
    controls = [
        (m, i, extra, a)
        for m, i, extra, a in product(METHODS, IDS, (10.0, 20.0), (0.0, 0.35))
    ]
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        tables = pool.map(one, controls, chunksize=2)
    cols = "law id s a source target extra T alpha degree "
    save(
        "dual",
        cols + "status surplus rows",
        [r for group, proof in tables for r in group],
    )
    save(
        "dual_terms",
        cols + "type x v drive weight term",
        [r for group, proof in tables for r in proof],
    )
    upper()


if __name__ == "__main__":
    main()

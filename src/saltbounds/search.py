"""Compute proposed dual weights. Accept a forecast only after interval verification."""

from math import sqrt, fsum
from collections import namedtuple
from fractions import Fraction as F
import json
import numpy as np
from scipy.optimize import brentq
from .moments import Liquid, consistent
from .thermo import drive as exact_drive, R as exact_R
from .data import require
from .certificates import certify

R = float(exact_R)
Ineq = namedtuple("Ineq", "id sense x s sign b")
Feed = namedtuple("Feed", "id x t")


def drive(s, x, t):
    return float(exact_drive(s, F(str(x)), F(str(t))).mid)


def polynomials(rows, n=1):
    u = np.unique([0.0, 1.0, *[w.x for w in rows]])
    pts = np.unique(np.r_[u, np.linspace(0, 1, n + 1)])
    mid = (pts[1:] + pts[:-1]) / 2
    width = np.diff(pts)
    N = len(rows)
    # Polynomial on each interval is a + b y + c y² with y=(z-mid)/halfwidth.
    const = np.zeros(N)
    Q = np.zeros((N, 3, len(mid)))
    for i, w in enumerate(rows):
        x = w.x
        const[i] = -0.5 * w.sign * ((1 - x) if w.s else x) ** 2
        if w.s:
            left = mid < x
            Q[i, 0, left] = const[i]
            Q[i, 0, ~left] = -0.5 * w.sign * (1 - mid[~left]) ** 2
            Q[i, 1, ~left] = 0.5 * w.sign * (1 - mid[~left]) * width[~left]
            Q[i, 2, ~left] = -0.125 * w.sign * width[~left] ** 2
        else:
            left = mid < x
            Q[i, 0, left] = -0.5 * w.sign * (x - mid[left]) * (x + mid[left])
            Q[i, 1, left] = 0.5 * w.sign * mid[left] * width[left]
            Q[i, 2, left] = 0.125 * w.sign * width[left] ** 2
    return const, pts, Q


def integrate(abc):
    a, b, c0 = abc
    knots = [-1.0, 1.0]
    if c0 == 0.0:
        if b != 0.0:
            knots.append(-a / b)
    else:
        D = b * b - 4 * a * c0
        if D > 0:
            h = -0.5 * (b + np.copysign(sqrt(D), b))
            if h:
                knots.extend([h / c0, a / h])
    z = sorted(t for t in knots if -1.0 <= t <= 1.0)
    return 0.5 * fsum(
        abs((u - t) * (a + b * (t + u) / 2 + c0 * (t * t + t * u + u * u) / 3))
        for t, u in zip(z, z[1:])
    )


def splits(seq, tol):
    order = sorted(seq, key=lambda w: w.x)
    if any(
        abs(a.x - b.x) < 1.0e-14 and abs(a.t - b.t) > 2 * tol + 1.0e-10
        for a in order
        for b in order
    ):
        return

    def increasing(P):
        return all(
            u.t - v.t <= 2 * tol + 1.0e-10 for k, u in enumerate(P) for v in P[k + 1 :]
        )

    for i in range(len(order) + 1):
        if increasing(order[:i][::-1]) and increasing(order[i:]):
            yield [(v, int(h >= i)) for h, v in enumerate(order)]


def rows(split, tol, dx=0.0, perturb=0.0, U=900.0):
    def make(v, s, sign):
        x = v.x - sign * (2 * s - 1) * dx
        t = v.t + sign * tol
        b = -sign * drive(s, x, t) + perturb * abs(1 / t - 1 / U) / R
        return Ineq(v.id, "upper" if sign == 1 else "lower", x, s, sign, b)

    return [make(v, s, sg) for v, w in split for s, sg in ((0, 1), (1, 1), (w, -1))]


def make(x, L, con):
    o = Liquid([x, *[w.x for w in con]], L)
    o.apply(con)
    return o


def upper(con, x, L, source, q):
    """Upper on partial specified by source = [(s, signed coefficient), ...]."""
    rhs = np.array([w.b for w in con])
    test = list(con) + [Ineq("t", "target", x, s, 1.0, 0.0) for s, a in source]
    z, p, P = polynomials(test)
    q = np.maximum(q, 0.0)
    # Exact constant-curvature moment is unbounded, cancel it first.
    rhsq = np.r_[q, [-a for s, a in source]]
    gap = rhsq @ z
    if gap != 0.0:
        i = np.argmax(-np.sign(gap) * z[: len(q)])
        require(z[i] * gap < 0.0, "failed z[i] * gap < 0.0")
        q[i] -= gap / z[i]
        rhsq[i] = q[i]
    require(
        abs(rhsq @ z) < 1e-12 * max(1.0, q.sum()),
        "failed abs(rhsq @ z) < 1e-12 * max(1.0, q.sum())",
    )
    K = np.einsum("i,ijk->jk", rhsq, P)
    return q @ rhs + L * sum(integrate(t) * h for t, h in zip(K.T, np.diff(p)))


def weights(target, vec, con):
    v = np.maximum(0.0, vec)
    # Preserve sign and tiny missing terms may be repaired by the checker.
    v[v < max(v) * 1.0e-10] = 0.0
    return dict(
        target=target,
        multipliers=[(w.id, w.s, w.sign, float(a)) for w, a in zip(con, v) if a > 0],
    )


def certificate(seq, v, L, dx=0.0, B=0, U=800):
    cases = []
    for split in splits(seq, 2.0):
        n = sum(1 - i for _, i in split)
        con = rows(split, 2.0, dx, B, U)
        o, z = consistent(con, tol=1.0e-10)
        if not z.solved:
            o, z = consistent(con, tol=1.0e-8)
        require(z.solved, "failed z.solved")
        if z.obj > L + 0.00001:
            cases.append(dict(n=n, excluded=weights(None, o.multipliers[1:], con)))
            continue

        interval = []
        for s in (0, 1):
            for sign in (-1, 1):
                x = v.x + sign * (2 * s - 1) * dx
                o = make(x, L, con)
                sol = o.solve(-sign * o.value(x, s), 1.0e-10)
                if not sol.solved:
                    sol = o.solve(-sign * o.value(x, s), 1.0e-8)
                require(sol.solved, "failed sol.solved")
                y = upper(con, x, L, [(s, sign)], o.multipliers[1:])

                def g(t):
                    return drive(s, x, t) + sign * (y + B * abs(1 / t - 1 / U) / R)

                t = 599.0 if g(600.0) < 0 else brentq(g, 600.0, 1100.0)
                interval.append(weights((s, sign, float(t)), o.multipliers[1:], con))
        cases.append(dict(n=n, interval=interval))
    return dict(train=[w.id for w in seq], key=v.id, L=L, cases=cases)


def predict(training, key, x, L=24, dx=0, B=0, U=800):
    """Return a checked bound and JSON-compatible evidence, or fail without a prediction."""
    require(
        key not in training and len(training) >= 2,
        "training/target overlap or insufficient data",
    )
    training = {i: (F(str(a)), F(str(t))) for i, (a, t) in training.items()}
    x = F(str(x))
    seq = [Feed(i, float(a), float(t)) for i, (a, t) in training.items()]
    case = certificate(
        seq, Feed(key, float(x), None), float(L), float(dx), float(B), float(U)
    )
    decoded = json.loads(json.dumps(case), parse_float=F)
    return certify(
        decoded, training, x, L=F(str(L)), dx=F(str(dx)), B=F(str(B)), U=F(str(U))
    ), case

"""Ferromagnetic two-state ordering with cliques sharing single sites.

The cavity recursion is exact on a factor tree. The homogeneous bulk pressure
is a model for a locally tree-like incidence network, not a liquid identity.
"""

import sys
from pathlib import Path
from collections import Counter
from functools import lru_cache
from math import comb, log
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "framework"))
from liquid import R
from references import LI_K

NETWORKS = {
    "edges": (2,) * 8,
    "triangles": (3,) * 4,
    "mixed": (3, 3, 4, 2),
    "quartets": (4, 4, 3),
    "quintets": (5, 5),
    "isolated": (9,),
    "z12": (4,) * 4,
    "z16": (5,) * 4,
}


@lru_cache(None)
def states(n):
    j = np.arange(n + 1)
    m = 2 * j - n
    return m, (m * m - n) / 2, np.log([comb(n, i) for i in j])


def ensemble(n, b, k):
    """Log partition and first two cumulants of spin and pair sums."""
    m, p, w = states(n)
    a = np.asarray(b)[..., None] * m + np.asarray(k)[..., None] * p + w
    top = a.max(axis=-1, keepdims=True)
    v = np.exp(a - top)
    norm = v.sum(axis=-1, keepdims=True)
    prob = v / norm
    avg = lambda q: np.sum(prob * q, axis=-1)
    M, P = avg(m), avg(p)
    return (
        (top + np.log(norm))[..., 0],
        M,
        P,
        avg(m * m) - M * M,
        avg(m * p) - M * P,
        avg(p * p) - P * P,
    )


def message(s, b, k):
    plus = ensemble(s - 1, b + k, k)
    minus = ensemble(s - 1, b - k, k)
    value = (plus[0] - minus[0]) / 2
    db = (plus[1] - minus[1]) / 2
    dk = (plus[2] + plus[1] - minus[2] + minus[1]) / 2
    return value, db, dk


def solve(sizes, t, h, j):
    """Return G,H,Cp per site, magnetization, positive-branch margin and edge correlation.

    All energies in J/mol, heat in J/mol/K. Field h and total coupling j in K.
    """
    counts = Counter(sizes)
    if not counts or any(type(k) is not int or k < 2 for k in sizes):
        raise ValueError("Each group must have at least two sites")
    if (
        not all(np.all(np.isfinite(a)) for a in (t, h, j))
        or np.any(np.asarray(t) <= 0)
        or np.any(np.asarray(h) <= 0)
        or np.any(np.asarray(j) < 0)
    ):
        raise ValueError("Need positive temperatures and fields, nonnegative coupling")
    d = len(sizes)
    z = sum(s - 1 for s in sizes)
    field, k = np.broadcast_arrays(np.asarray(h) / t, np.asarray(j) / (z * np.asarray(t)))
    u = {s: (s - 1) * k for s in counts}

    def total(w):
        return sum(n * w[s] for s, n in counts.items())

    for _ in range(40):
        y = field + total(u)
        msgs = {s: message(s, y - u[s], k) for s in counts}
        a = {s: ms[1] / (1 + ms[1]) for s, ms in msgs.items()}
        gap = 1 - total(a)
        if np.any(gap <= 0):
            raise ArithmeticError("Lost positive stable branch")
        delta = {s: (ms[0] - u[s]) / (1 + ms[1]) for s, ms in msgs.items()}
        dy = total(delta) / gap
        if (
            max(np.max(abs(ms[0] - u[s])) for s, ms in msgs.items()) < 1e-13
            and np.max(abs(dy)) < 1e-12
        ):
            break
        u = {s: u[s] + delta[s] + a[s] * dy for s in counts}
    else:
        raise ArithmeticError("Cavity iteration failed")
    # Dots denote derivatives in ln(1/T), including all implicit fields.
    e = {s: k * ms[2] / (1 + ms[1]) for s, ms in msgs.items()}
    dot_y = (field + total(e)) / gap
    m = np.tanh(y)
    phi = -(d - 1) * np.logaddexp(y, -y) - log(2.0)
    energy = h * m
    cp = field * (1 - m * m) * dot_y
    pairs = 0.0
    for s, n in counts.items():
        b = y - u[s]
        dot_b = (1 - a[s]) * dot_y - e[s]
        log_z, mean, p, _, cov, var = ensemble(s, b, k)
        if np.max(abs(mean / s - m)) > 2.0e-12:
            raise ArithmeticError("Inconsistent clique marginals")
        phi = phi + n / s * log_z
        energy = energy + n / s * (j / z) * p
        pairs = pairs + n / s * p
        cp = cp + n / s * k * (cov * dot_b + var * k)
    return -R * t * phi, -R * energy, R * cp, m, gap, 2 * pairs / z


def values(sizes, t, params):
    u, h, j = params
    g, ent, c, m, gap, corr = solve(sizes, t, h, j)
    g = g + u
    ent = ent + u
    for mixed, ref in LI_K.modes:
        for theta, sign in [(mixed, 1), (ref, -1)]:
            y = theta / t
            g = g + sign * R * t * np.log(-np.expm1(-y))
            ent = ent + sign * R * theta / np.expm1(y)
            c = c + sign * R * (y / (2 * np.sinh(y / 2))) ** 2
    return g, ent, c, m, gap, corr

"""Thermodynamic kernel and state diagnostics for shared coordination."""

from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from scipy.special import expit, xlogy
from ladder35 import R, features, coupling, balance
from solids36 import FIXED


@dataclass(frozen=True)
class Law:
    rule: tuple = FIXED
    degree: int = 1  # zero denotes the random limit
    share: str = "free"
    z: int = 6

    def __post_init__(self):
        if (
            self.degree < 0
            or self.share not in ("free", "energy", "full")
            or self.z < 2
        ):
            raise ValueError("Invalid graph degree or sharing law")
        if self.degree == 0 and self.share != "free":
            raise ValueError("Random limit uses shared free energy")

    @property
    def key(self):
        term = self.rule[1]
        if isinstance(term, tuple):
            term = "_".join(term)
        return f"{self.rule[0]}_{term}_d{self.degree}_{self.share}_z{self.z}"

    def __call__(self, s, a, x, t):
        return evaluate(s, a, x, t, self, False)[0]


@lru_cache(maxsize=2048)
def energy(s, a, rule, z):
    w = coupling(s, a, rule)
    if rule[0] == "cluster":
        i = features(s, a)[0]
        w = w - (i[:, None] + i[None, :]) / z
    return w


def center(A):
    self = A.diagonal(axis1=-2, axis2=-1)
    return A - 0.5 * (self[..., None, :] + self[..., :, None])


def shell(s, a, t, law):
    """Log kernel and J/mol first/second temperature responses per shared edge."""
    d = law.degree or 1
    divisor = d if law.share == "free" else 1
    scale = d if law.share == "energy" else 1
    u = energy(s, a, law.rule, law.z) / scale
    rt = R * t
    if law.rule[0] == "cluster":
        odds = -u / rt - np.log(law.z - 1)
        p = expit(odds)
        logz = np.logaddexp(0, odds)
        h = p * u
        cp = p * (1 - p) * u * u / (rt * t)
    else:
        logz = -u / rt
        h = u
        cp = np.zeros_like(u)
        p = np.zeros_like(u)
    return center(logz) / divisor, center(h) / divisor, center(cp) / divisor, p


def pair_balance(x, K):
    # Closed solution for M_12 from M_12² = K² M_11 M_22. Compute diagonals
    # without catastrophic subtraction even at a sharply ordered 50:50 point.
    k = K[0, 1]
    a, b = x
    root = np.hypot(a - b, 2 * np.sqrt(a * b) / k)
    m = 2 * a * b / (1 + root)
    lo = np.hypot(a - b, 2 * m / k)
    larger = 0.5 * (lo + abs(a - b))
    smaller = (m / k) ** 2 / larger
    diag0, r = (larger, smaller) if a >= b else (smaller, larger)
    return np.sqrt([diag0, r]), np.array([[diag0, m], [m, r]])


def allocation(x, logK):
    if len(x) == 1:
        return np.ones(1), np.ones((1, 1))
    K = np.exp(logK)
    if len(x) == 2:
        return pair_balance(x, K)
    return balance(x, K)


def evaluate(s, a, x, t, law=Law(), response=True):
    """Potentials and optionally Gex, Hmix, Cpex, M, closed share, Sconf/R, curvature."""
    x = np.asarray(x, float)
    if (
        len(s) != len(x)
        or np.min(x) <= 0.0
        or abs(x.sum() - 1) > 1e-10
        or t <= 0
        or len(set(s)) != len(s)
    ):
        raise ValueError("active fractions must be positive and sum to one")
    return thermo(x, t, law.degree, *shell(s, a, t, law), response=response)


def thermo(x, t, d, logK, h, c, p, response=True):
    rt = R * t
    ideal = np.log(x)
    if d:
        b, m = allocation(x, logK)
        mx = d * rt * (np.log(b) - ideal)
    else:
        m = np.outer(x, x)
        y = logK @ x
        mx = -rt * (y - 0.5 * x @ y)
    mu = mx + rt * ideal
    if not response:
        return (mu,)
    factor = (d or 1) / 2
    ge = mx @ x
    he = factor * np.sum(m * h)
    ce = factor * np.sum(m * c)
    if d:
        # d ln b/dT from exact differentiation of rows. The response is a
        # projected variance, avoiding subtraction near saturation.
        bmat = np.diag(x) + m
        adj = np.linalg.solve(bmat, (m * h).sum(axis=1))
        centered = h - adj[:, None] - adj[None, :]
        ce += factor * np.sum(m * centered**2) / (rt * t)
        W = m / np.sqrt(np.outer(x, x))
        if len(x) > 1:
            lam = np.linalg.eigvalsh(W)[-2]
            curvature = 1 - d + d / (1 + lam)
        else:
            curvature = np.nan
        info = xlogy(m, m / np.outer(x, x)).sum()
        sc = -x @ ideal - factor * info
    else:
        if len(x) > 1:
            # Orthogonal tangent in ideal metric.
            Q = np.linalg.qr(np.sqrt(x)[:, None], mode="complete")[0][:, 1:]
            v = Q * np.sqrt(x[:, None])
            curvature = 1 - np.linalg.eigvalsh(v.T @ logK @ v)[-1]
        else:
            curvature = np.nan
        sc = -x @ ideal
    return mu, ge, he, ce, m, (m * p).sum(), sc, curvature

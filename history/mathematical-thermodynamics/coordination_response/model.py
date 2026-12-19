"""A common Gibbs potential with prescribed or annealed coordination.

All thermodynamic variables are per mole of formula units at constant pressure.
x is an array with trailing dimension 3, and t is a scalar in kelvin.
The unconstrained Hessians are derivatives of the extensive potential at N=1.
"""

from dataclasses import dataclass
from functools import lru_cache
import numpy as np

from probe import FLINAK, R
from environment import Environment, apply
from population import FIXED, reference, moments, weights, MEAN, trends

TRI = np.triu_indices(3, 1)
IDENTITY = np.eye(3)


@lru_cache(maxsize=4096)
def kernels(t):
    # f = sum_i x_i w_i (K x)_i / sum_i x_i w_i
    k = np.zeros((3, 3, 3))
    k[:, TRI[0], TRI[1]] = 2 * np.asarray([p.values(t) for p in FLINAK.pairs]).T
    return k + k.transpose(0, 2, 1)


def dot(a, b):
    return (a * b).sum(axis=-1)


def outer(a, b):
    return a[..., None] * b[..., None, :]


def diag(d):
    return d[..., None] * IDENTITY


def part(x, w, k):
    d = dot(w, x)
    kx = x @ k
    f = dot(x * w, kx) / d
    cost = (kx - f[..., None]) / d[..., None]
    mu = cost * w + (x * w @ k) / d[..., None]
    return f, cost, mu


def frozen_xx(w, k, mu, d):
    return ((w[..., None] + w[..., None, :]) * k - outer(w, mu) - outer(mu, w)) / d[..., None, None]


def force(x, w, k, L, mu, d):
    # The derivative of L_j with respect to amount i, without the displacement w'_j
    return (k - mu[..., None] - outer(w, L)) / d[..., None, None]


def equilibrium(x, t, model, k):
    """Solve stationarity in natural parameters. At a zero fraction the field
    is the insertion limit and costs no energy. It still affects the dilute mu.
    """
    z0, _, _, theta0, v0, log0 = reference(t, model)
    field = np.broadcast_to(theta0, x.shape)
    for step in range(60):
        z, v, _, logz = moments(field)
        w, p, q = weights(z, model)
        f, cost, mu = part(x, w, k)
        error = field - theta0 + cost * p / (R * t)
        if np.max(abs(error)) < 1e-13:
            break
        field = field - error
    else:
        raise ArithmeticError("Site iteration did not converge")
    kl = (field - theta0) * (z - MEAN) - (logz - log0)
    return z, v, w, p, q, f, cost, mu, kl


def motif(x, t):
    # G3 = 20 lambda R T nLi nNa nK^3 / N^4 evaluated at N=1
    powers, c = FLINAK.motif
    powers = np.array(powers)
    coeff = 20 * c * R * t
    a = coeff * np.prod(x**powers, axis=-1)
    f = powers * np.prod(x[..., None, :] ** (powers - IDENTITY), axis=-1) * coeff
    powers2 = powers - IDENTITY[:, None, :] - IDENTITY[None, :, :]
    h = (
        (outer(powers, powers) - diag(powers))
        * np.prod(x[..., None, None, :] ** np.maximum(powers2, 0), axis=-1)
        * coeff
    )
    return (
        a,
        f - 4 * a[..., None],
        h - 4 * (f[..., None] + f[..., None, :]) + 20 * a[..., None, None],
    )


@dataclass
class State:
    g: np.ndarray
    h: np.ndarray
    cp: np.ndarray
    mu: np.ndarray
    partial_h: np.ndarray
    xx: np.ndarray
    z: np.ndarray
    min_stiffness: np.ndarray
    release: np.ndarray
    penalty: np.ndarray


def state(x, t, model=FIXED, *, extrapolate=False):
    if np.ndim(t) or not np.isfinite(t) or t <= 0:
        raise ValueError("Expected one positive temperature")
    if not extrapolate and not FLINAK.interval[0] <= t <= FLINAK.interval[1]:
        raise ValueError("Outside parent range, pass extrapolate=True only for a sensitivity check")
    x = np.asarray(x, dtype=float)
    if (
        x.ndim == 0
        or x.shape[-1] != 3
        or x.size == 0
        or np.any((x < 0) | ~np.isfinite(x))
        or np.max(abs(x.sum(axis=-1) - 1)) > 1.0e-11
    ):
        raise ValueError("Expected nonnegative LiF, NaF, KF mole fractions that sum to one")
    if isinstance(model, Environment):
        return apply(x, t, model, state(x, t, model.base, extrapolate=extrapolate))
    kg, kh, kc = kernels(t)
    rt = R * t
    z0, dz0, *_ = reference(t, model)
    if model.relax:
        z, v, w, p, q, g, cost, mu, kl = equilibrium(x, t, model, kg)
        d = dot(x, w)
        h, lh, muh = part(x, w, kh)
        cp = part(x, w, kc)[0]
        xx = frozen_xx(w, kg, mu, d)
        sx = np.sqrt(x)
        m = (
            diag(rt / v + q * cost)
            - outer(sx * p, sx * p) * (cost[..., None] + cost[..., None, :]) / d[..., None, None]
        )
        stiffness = np.linalg.eigvalsh(m)[..., 0]
        if np.any(stiffness <= 0):
            raise ArithmeticError("Unstable population branch")
        # Normalize by sqrt(x_i) on both legs before taking pure limits.
        cross = force(x, w, kg, cost, mu, d) * (sx * p)[..., None, :]
        hz = sx * (p * lh + R * model.gap)
        solved = np.linalg.solve(
            m, np.concatenate([cross.swapaxes(-1, -2), hz[..., None]], axis=-1)
        )
        xx = xx - cross @ solved[..., :3]
        release = dot(hz, solved[..., 3]) / t
        penalty = rt * dot(x, kl)
        g += penalty
        mu += rt * kl
        h += R * dot(x, (z - z0) * model.gap)
        muh += R * (z - z0) * model.gap - (cross @ solved[..., 3:])[..., 0]
        cp += release - R * dot(x, model.gap * dz0) / t
    else:
        z = np.broadcast_to(z0, x.shape)
        w, dw, ddw = trends(t, model)
        d = dot(x, w)
        g, cost, mu = part(x, w, kg)
        h, lh, muh = part(x, w, kh)
        cp = part(x, w, kc)[0]
        dg = dot(x * dw, cost)
        dh = dot(x * dw, lh)
        ddg = dot(x * ddw, cost) - 2 * dot(x, dw) * dg / d
        h -= dg
        cp += (2 * dh - dg - ddg) / t
        muh -= dw * cost + (force(x, w, kg, cost, mu, d) @ (x * dw)[..., None])[..., 0]
        xx = frozen_xx(w, kg, mu, d)
        stiffness = np.full_like(g, np.nan)
        release = penalty = np.zeros_like(g)
    if model.motif:
        a, b, c = motif(x, t)
        g += a
        mu += b
        xx += c
    return State(g, h, cp, mu, muh, xx, z, stiffness, release, penalty)

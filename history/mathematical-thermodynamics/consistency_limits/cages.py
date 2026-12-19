"""No-fit response functions built out of binomial cage counts."""

from dataclasses import dataclass
import numpy as np
from base27 import CENTRAL, R
from population import BASE, ETA, FIXED
from environment import ANCHOR_T, ANCHOR_ADD, order, spin_limit, distribution
from evaluate import value
from model import state

W = BASE**ETA
R0 = W[0] / (W[0] + W[2])
PIVOT = np.array([R0, 1.0 - R0])


@dataclass(frozen=True)
class Gate:
    name: str
    li: tuple
    k: tuple
    both: bool = False
    channels: str = ""
    sampling: str = "path"


EMPTY = (0,)
PAIR = (1,)
TRIPLE = (2,)
TWO = (0, 1)
CASES = (
    Gate("fixed", (), ()),
    Gate("add", EMPTY, EMPTY),
    Gate("pair", PAIR, PAIR),
    Gate("pair_Li", PAIR, EMPTY),
    Gate("pair_K", EMPTY, PAIR),
    Gate("triple", TRIPLE, TRIPLE),
    Gate("triple_Li", TRIPLE, EMPTY),
    Gate("triple_K", EMPTY, TRIPLE),
    Gate("redundant", TWO, TWO),
    Gate("redundant_Li", TWO, EMPTY),
    Gate("redundant_K", EMPTY, TWO),
    Gate("independent", EMPTY, EMPTY, True),
    Gate("ind_pair", PAIR, PAIR, True),
    Gate("ind_triple", TRIPLE, TRIPLE, True),
    Gate("joint", PAIR, PAIR, False, "both"),
    Gate("trace", PAIR, PAIR, False, "trace"),
    Gate("dipole", PAIR, PAIR, False, "dipole"),
    Gate("ind_trace", PAIR, PAIR, True, "trace"),
    Gate("ind_dipole", PAIR, PAIR, True, "dipole"),
)
GATES = {c.name: c for c in CASES}


def factors(t, sampling="path"):
    if sampling.startswith("only"):
        n = int(sampling[4:])
        assert 6 <= n <= 13
        return np.asarray([n]), np.asarray([[1.0], [0.0], [0.0]])
    if sampling == "frozen":
        from environment import STATIC_ANCHOR

        return distribution(783.15, STATIC_ANCHOR)
    if sampling == "shared":
        n, w = factors(t)
        return n - 2, w
    if sampling not in ("path", "center"):
        raise ValueError(sampling)
    if np.ndim(t) == 0 and sampling == "center":
        from environment import CENTER_ANCHOR

        return distribution(float(t), CENTER_ANCHOR)
    if np.ndim(t) == 0:
        return distribution(float(t), ANCHOR_ADD)
    from population import P, GAP, SUPPORT, TSTAR, CENTER

    y = (1 / TSTAR - 1 / t)[..., None, None]
    p = P * (SUPPORT if sampling == "path" else 1.0) * np.exp(GAP[:, None] * y * CENTER)
    p = p / p.sum(axis=-1, keepdims=True)
    q = GAP[:, None] * SUPPORT / t[..., None, None]
    z = q - (p * q).sum(axis=-1, keepdims=True)
    dp = p * z
    ddp = p * (z * z - z - (p * z * z).sum(axis=-1, keepdims=True))

    def pair(u, v):
        return (u[..., 0, :3, None] * v[..., 2, None, 2:]).reshape(
            t.shape + (18,)
        ) @ CONVOLVE

    return np.arange(6, 14), np.stack(
        [
            pair(p, p),
            pair(dp, p) + pair(p, dp),
            pair(ddp, p) + pair(p, ddp) + 2 * pair(dp, dp),
        ]
    )


CONVOLVE = np.eye(8)[np.add.outer(np.arange(3), np.arange(6)).ravel()]


def occupancy(p, n, idx):
    """Value, first and second derivatives of binomial event probability."""
    z = p[..., None]
    q = 1 - z
    u = 0.0 * z * n
    a = b = c = u
    for j in idx:
        k = n - j
        pref = (1, n, n * (n - 1) / 2)[j]
        f = z**j
        df = j * z ** max(0, j - 1)
        ddf = j * (j - 1) * z ** max(0, j - 2)
        q0 = pref * q ** (k - 2)
        a = a + q0 * q * q * f
        b = b + q0 * q * (q * df - k * f)
        c = c + q0 * (q * q * ddf - 2 * k * q * df + k * (k - 1) * f)
    return np.stack([a, b, c])


def response(p, t, law, second=False):
    """Value, d_logT, d_p and (optionally) d2_logT, d2_p. p is path share."""
    n, c = factors(t, law.sampling)

    def open_side(z, idx):
        f, g, h = occupancy(z, n, idx)

        def dot(a, b):
            return np.sum(a * b, axis=-1)

        return (
            1 - dot(c[0], f),
            -dot(c[1], f),
            -dot(c[0], g),
            -dot(c[2], f),
            -dot(c[0], h),
        )

    def combo(p):
        a, b, g, u, k = open_side(p[..., 0], law.li)
        e, f, h, v, l2 = open_side(p[..., 1], law.k)
        together = (
            a + e,
            b + f,
            np.stack([g, h], axis=-1),
            u + v,
            np.stack([k, g * 0, h * 0, l2], axis=-1),
        )
        if not law.channels and not law.both:
            return together
        if law.both:
            # Independent trial neighborhoods with common marginal law.
            joint = (
                a * e,
                b * e + f * a,
                np.stack([g * e, h * a], axis=-1),
                u * e + v * a + 2 * b * f,
                np.stack([k * e, g * h, g * h, l2 * a], axis=-1),
            )
        else:
            # Inclusion-exclusion. p0, p1 = weighted Li and K shares.
            assert law.li == law.k == PAIR
            x, y = p[..., 0, None], p[..., 1, None]
            z = 1.0 - x - y
            h0 = n * (n - 1) * z ** (n - 4)
            w = x * y * h0 * z * z
            r = n - 2
            dx = h0 * y * (z * z - r * x * z)
            dy = h0 * x * (z * z - r * y * z)
            dxx = h0 * r * y * ((r - 1) * x - 2 * z)
            dyy = h0 * r * x * ((r - 1) * y - 2 * z)
            dxy = h0 * (z * z - r * z * (x + y) + r * (r - 1) * x * y)

            def avg(q, order=0):
                return (q * c[order]).sum(axis=-1)

            joint = (
                a + e - 1 + avg(w),
                b + f + avg(w, 1),
                np.stack([g + avg(dx), h + avg(dy)], axis=-1),
                u + v + avg(w, 2),
                np.stack([k + avg(dxx), avg(dxy), avg(dxy), l2 + avg(dyy)], axis=-1),
            )
        if law.channels in ("", "both"):
            return joint
        if law.channels not in ("trace", "dipole"):
            raise ValueError(law)
        longitudinal = 1 if law.channels == "trace" else 4
        return tuple(v + longitudinal * w for v, w in zip(together, joint))

    a, b, g, c0, k = combo(p)
    z, d, _, w, _ = combo(PIVOT)
    q = a / z
    dq = (b - d * q) / z
    grad = g / np.asarray(z)[..., None]
    if not second:
        return q, dq, grad
    return (
        q,
        dq,
        grad,
        (c0 - w * q - 2 * d * dq) / z,
        (k / np.asarray(z)[..., None]).reshape(q.shape + (2, 2)),
    )


def geometry(x):
    den = x @ W
    p = x * W / den[..., None]
    v = p[..., [0, 2]]
    grad = (np.eye(3)[[0, 2]] - v[..., None]) * W / den[..., None, None]
    rho = 2 * (W[0] + W[2]) * x[..., 0] * x[..., 2] / den
    g = (
        2
        * (W[0] + W[2])
        * (x[..., 0, None] * np.eye(3)[2] + x[..., 2, None] * np.eye(3)[0])
        / den[..., None]
        - rho[..., None] * W / den[..., None]
    )
    return v, grad, rho, g


def local(p, t, law, par=CENTRAL, second=False):
    _, h, j = par
    r, d, grad, *extra = response(p, t, law, second)
    m, y, v, s = spin_limit(t, h * r, j)
    f = R * (0.5 * j * m * m - t * np.log(np.cosh(y)))
    u = -R * (h * r * m + 0.5 * j * m * m)
    e = u + R * h * m * d
    a, b, c = order(t, par)
    mu = -(R * h * m)[..., None] * grad
    if not second:
        return f - a, e - b, mu
    dd, k = extra
    cp = R * v / s * (y - h * d / t) ** 2 + R * h * m * (dd - d) / t
    hess = (
        -(R * h * m)[..., None, None] * k
        - (R * h * h * v / (s * t))[..., None, None]
        * grad[..., None]
        * grad[..., None, :]
    )
    return f - a, e - b, mu, cp - c, hess


def prepare(x, law, par=CENTRAL):
    v, u, r, g = geometry(x)
    a, b, c = local(v, ANCHOR_T, law, par)
    return v, u, r, g, a, c


def result(x, t, law, par=CENTRAL, prepared=None):
    if prepared is None:
        prepared = prepare(x, law, par)
    v, u, r, g, a, c = prepared
    f, e, q = local(v, t, law, par)
    y = t / ANCHOR_T
    mu = (f - a * y)[..., None] * g + r[..., None] * (
        (q - np.asarray(y)[..., None] * c)[..., None] * u
    ).sum(axis=-2)
    H, M = value(x, t, par, FIXED)
    return H + r * e, M + mu


def corrected(x, t, law):
    v, u, r, g = geometry(x)
    d = x @ W
    base = state(x, t, FIXED)
    _, h, _, cp, _ = local(v, t, law, second=True)
    hess = 0.0
    for factor, temp in [(1.0, t), (-t / ANCHOR_T, ANCHOR_T)]:
        a, _, b, _, c = local(v, temp, law, second=True)
        slope = (u * b[..., None]).sum(axis=-2)

        def cross(p, q):
            return p[..., None] * q[..., None, :] + q[..., None] * p[..., None, :]

        # rho is extensive, the shares are degree zero.
        hx = (2 * (W[0] + W[2]) * cross(np.eye(3)[0], np.eye(3)[2]) - cross(g, W)) / d[
            ..., None, None
        ]
        hy = u.swapaxes(-2, -1) @ c @ u - cross(slope, W) / d[..., None, None]
        hess += factor * (
            a[..., None, None] * hx + cross(g, slope) + r[..., None, None] * hy
        )
    return base.h + r * h, base.cp + r * cp, base.xx + hess

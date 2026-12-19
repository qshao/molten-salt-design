"""Retain the Li–K coordination response in a ten-coefficient quaternary.

Treat contacts with Na and Cs as unblocking (bath), or project to Li–K
first (pair). Use an internally normalized equimolar response for each.
"""

from dataclasses import dataclass
import numpy as np
from base28 import R
from base27 import CENTRAL
from assembly import Mix, Basis, ht, FLINAK, fields
from cages import factors, occupancy, spin_limit, ANCHOR_T
from fields28 import outer, sym
from transfer28 import Trial
from competition import Crust


def axis(t, par):
    t = np.asarray(t)
    _, h, j = par
    m, y, v, s = spin_limit(t, h, j)
    p, q, c = bands(t)
    return np.stack(
        (
            R * (0.5 * j * m * m - t * np.log(np.cosh(y))) + p,
            -R * (h * m + 0.5 * j * m * m) + q,
            R * v * y * y / s + c,
        )
    )


def path(p, law):
    n = np.arange(6, 14)
    rank = {"fixed": 0.0, "trace": 1.0, "dipole": 4.0, "pair": 0.0}[law]
    if law == "fixed":
        u = p[..., 0, None] + np.zeros_like(n, float)
        return np.ones_like(u), np.zeros(u.shape + (2,)), np.zeros(u.shape + (2, 2))
    a, b = p[..., 0, None], p[..., 1, None]
    v = 1.0 - a - b
    f, df, ddf = occupancy(a[..., 0], n, (1,))
    g, dg, ddg = occupancy(b[..., 0], n, (1,))
    r = n - 2
    m = rank * n * (n - 1) * v ** (r - 2)
    y = 2 + rank - (1 + rank) * (f + g) + m * a * b * v * v
    x1 = -(1 + rank) * df + m * b * v * (v - r * a)
    x2 = -(1 + rank) * dg + m * a * v * (v - r * b)
    h1 = -(1 + rank) * ddf + m * b * r * ((r - 1) * a - 2 * v)
    h2 = -(1 + rank) * ddg + m * a * r * ((r - 1) * b - 2 * v)
    h3 = m * (v * v - r * v * (a + b) + r * (r - 1) * a * b)
    return (
        y,
        np.stack((x1, x2), -1),
        np.stack((h1, h3, h3, h2), -1).reshape((*y.shape, 2, 2)),
    )


def bands(t):
    g = u = c = 0.0
    for w, v in FLINAK.pairs[1].modes:
        for k, sign in [(w, 1.0), (v, -1.0)]:
            z = k / t
            g += sign * R * t * np.log(-np.expm1(-z))
            u += sign * R * k / np.expm1(z)
            c += sign * R * z * z * np.exp(z) / np.expm1(z) ** 2
    return g, u, c


class Chain:
    def __init__(self, m, x, second):
        ids = list(m.ids)
        n = len(ids)
        i, j = ids.index(0), ids.index(2)
        a, b = np.eye(n)[[i, j]]
        self.m = m
        if m.size in ("linear", "compact", "edge"):
            from cages import W

            w = np.r_[W, 0, ht.RAD[4] ** 0.5 * W[2] / ht.RAD[2] ** 0.5][ids]
        elif m.size in ("bridge", "common", "shell"):
            w = np.sqrt(ht.RAD[ids])
        else:
            raise ValueError(m.size)
        sub = a + b if m.scope == "pair" else np.ones(n)
        w = w * sub
        d = x @ w
        if second and np.any(d <= 0):
            raise ValueError("No second derivative at absent pair")
        d = np.where(d > 0, d, 1.0)
        den = d[..., None]
        rate = w / den
        ii, jj = x[..., i], x[..., j]
        p = x[..., [i, j]] * w[[i, j]] / den
        self.p = path(p, m.gate)
        self.peak = path(w[[i, j]] / (w[i] + w[j]), m.gate)[0]
        dp = (np.stack([a * w[i], b * w[j]]) - outer(p, w)) / den[..., None]
        self.dp = dp
        z = 2 * (w[i] + w[j])
        g = z * ii * jj / d
        g1 = z * (ii[..., None] * b + jj[..., None] * a) / den - g[..., None] * rate
        y = x @ sub
        self.r = g * y
        self.r1 = g1 * y[..., None] + g[..., None] * sub
        self.rate = rate
        self.second = second
        if second:
            self.r2 = (z * sym(a, b) / den[..., None] - sym(g1, rate)) * y[
                ..., None, None
            ] + sym(g1, sub)
        self.params = m.par
        self.at = self.kernel(np.asarray(ANCHOR_T))
        self.last = None

    def response(self, t):
        w = factors(t)[1]
        wt = w @ self.peak
        y, d, h = self.p
        val = np.einsum("k...j,...j->k...", w, y)
        grad = np.einsum("k...j,...ju->k...u", w, d)
        z, b, c = wt
        hess = None
        if self.second:
            hess = np.einsum("...j,...juv->...uv", w[0], h) / z[..., None, None]
        q = val[0] / z
        dq_log = (val[1] - b * q) / z
        u = (val[2] - c * q - 2 * b * dq_log) / z
        z, b, c = [a[..., None] for a in (z, b, c)]
        grad0 = grad[0] / z
        grad1 = (grad[1] - b * grad0) / z
        grad2 = (grad[2] - c * grad0 - 2 * b * grad1) / z
        return q, dq_log, u, grad0, grad1, grad2, hess

    def kernel(self, t):
        q, dq_log, u, dq, dl, du, hess = self.response(t)
        k, h, j = self.params
        m, y, v, s = spin_limit(t, h * q, j)
        chi = v / s
        w = y - h * dq_log / t
        g = k + R * (j * m * m / 2 - t * np.log(np.cosh(y)))
        a = k - R * (h * (q - dq_log) * m + 0.5 * j * m * m)
        cp = R * (chi * w * w + h * m * (u - dq_log) / t)
        bg, bh, bc = bands(t)
        value = np.stack((g + bg, a + bh, cp + bc))

        def vec(x):
            return np.asarray(x)[..., None]

        dy = vec(h / (t * s)) * dq
        dm = vec(v) * dy
        dg = -R * vec(h * m) * dq
        da = -R * (vec(h * m) * (dq - dl) + vec(t * w) * dm)
        dc = R * (
            -vec(2 * m * chi * w * w / s) * dy
            + vec(2 * chi * w) * (dy - vec(h / t) * dl)
            + vec(h / t) * (vec(u - dq_log) * dm + vec(m) * (du - dl))
        )
        slope = np.stack((dg, da, dc))
        k2 = None
        if self.second:
            k2 = -R * (
                vec(vec(h * m)) * hess + vec(vec(h * h * chi / t)) * outer(dq, dq)
            )
        return value, slope, k2

    def calc(self, t):
        t = np.asarray(t)
        if (
            self.last is not None
            and t.shape == self.last[0].shape
            and np.array_equal(t, self.last[0])
        ):
            return self.last[1:]
        y, b, c = self.kernel(t)
        a0, b0, c0 = self.at
        v = t / ANCHOR_T
        # Preserve the ordered G on this same geometry at the pivot.
        k, h, j = self.params
        m, u, *_ = spin_limit(ANCHOR_T, np.asarray(h), j)
        base = (
            k + R * (j * m * m / 2 - ANCHOR_T * np.log(np.cosh(u))) + bands(ANCHOR_T)[0]
        )
        y[0] -= v * (a0[0] - base)
        b[0] -= v[..., None] * b0[0]
        slope = np.einsum("j...u,...uk->j...k", b, self.dp)
        gradient = y[..., None] * self.r1 + self.r[..., None] * slope
        second = None
        if self.second:
            c -= v[..., None, None] * c0
            cur = np.einsum("...uv,...ui,...vj->...ij", c, self.dp, self.dp) - sym(
                slope[0], self.rate
            )
            second = (
                self.r2 * y[0, ..., None, None]
                + sym(slope[0], self.r1)
                + cur * self.r[..., None, None]
            )
        self.last = (t.copy(), self.r * y, gradient, second)
        return self.last[1:]


@dataclass(frozen=True)
class Pool(Mix):
    gate: str = "trace"
    scope: str = "bath"
    par: tuple = CENTRAL

    def build(self, x, second=False):
        if (
            self.law != "legacy"
            or self.method != "kohler"
            or "R" in self.sys
            or self.scope not in ("pair", "bath")
        ):
            raise ValueError(self)
        if "LK" not in self.edges:
            return super().build(x, second)
        return WithPath(self, np.asarray(x, float), second)


class WithPath(Basis):
    def __init__(self, m, x, second):
        super().__init__(m, x, second)
        self.chain = Chain(m, x, second)
        # Drop only the earlier Li-K term, preserving host entropy & induction.
        # Its U_K is proportional to the same coefficient as column 2.
        for a in (self.val, self.partial, self.hess):
            if a is not None:
                a[0] -= CENTRAL[0] * a[2]
                a[2] = 0.0

    def bulk(self, t):
        return super().bulk(t) + self.chain.calc(t)[0]

    def partials(self, t):
        b, g, _ = self.chain.calc(t)
        return (
            super().partials(t)
            + b[..., None]
            + g
            - (g * self.x).sum(axis=-1, keepdims=True)
        )

    def curvature(self, t):
        if self.hess is None or self.x.min() <= 0:
            raise ValueError("Require an interior point and second=True")
        h = (
            np.einsum("i...,i...kl->...kl", fields(self.m, t)[0], self.hess)
            + self.chain.calc(t)[2]
        )
        y = np.sqrt(self.x)
        normal = outer(y, y)
        p = np.eye(len(self.m.ids)) - normal
        k = h * normal / (R * np.asarray(t)[..., None, None])
        return np.linalg.eigvalsh(p @ k @ p + 50 * normal)[..., 0] + 1.0


@dataclass(frozen=True)
class Family(Trial):
    law: str = "legacy"
    size: str = "common"
    response: str = "large:optical:6"
    host: bool = True
    gate: str = "trace"
    scope: str = "bath"

    def crust(self, sys, method="kohler"):
        c = super().crust(sys, method)
        if "LK" not in c.model.edges:
            return c
        m = Pool(
            sys,
            self.law,
            method,
            self.size,
            self.rule,
            self.mode,
            self.nc,
            self.response,
            self.host,
            self.gate,
            self.scope,
        )
        return Crust(m, c.ref, c.ss, c.middle)

"""Occupation-conserving statistical Gibbs nodes on top of a shared binary scaffold."""

from dataclasses import dataclass, replace
from itertools import combinations
import numpy as np
from base29 import R
from pathscores import MAIN
from assembly import fields
from fields28 import KE, FIELD, CRYSTAL, outer, sym
from symbolic28 import strain
from electronic import CODES


def cell(z, t, E, F, mode):
    """G,H,Cp and first derivatives versus z, G second derivative, state fractions.
    E isolated, F for at least one of four spectator positions occupied.
    """
    rt = R * np.asarray(t)
    d = E - F
    a = np.expm1(-d / rt)
    b = 1 + a
    if mode == "fixed":
        r = 1 - z
        p = r**4
        h = F + d * p + 0.0 * rt
        g = h
        gz = hz = -4 * d * r**3 + 0.0 * rt
        gzz = 12 * d * r**2 + 0.0 * rt
        v = vz = 0.0 * h
        y = z
    else:
        if mode == "conserve":
            # Newton from zero for a strictly increasing, concave residual.
            y = 0.0 * z
            for _ in range(10):
                r = 1 - y
                y = y + (z * (1 + a * r**4) - y) / (1 + 4 * z * a * r**3)
            r = 1 - y
            D = 1 + a * r**4
            if np.max(abs(y - z * D)) > 1.0e-11:
                raise ArithmeticError("constraint")
            yz = D / (1 + 4 * z * a * r**3)
            odds = 1 + a * r**3
            # log Z against original Bernoulli prior after the exponential tilt.
            g = F + rt * (3 * np.log(D) - 4 * (1 - z) * np.log(odds))
            gz = 4 * rt * np.log(odds)
            gzz = -12 * rt * a * r**2 * yz / odds
        elif mode == "free":
            y = z
            r = 1 - y
            D = 1 + a * r**4
            yz = 1.0
            g = F - rt * np.log(D)
            gz = 4 * rt * a * r**3 / D
            gzz = 4 * rt * a * r**2 * (a * r**4 - 3) / D**2
        else:
            raise ValueError(mode)
        p = b * r**4 / D
        pz = -4 * b * r**3 * yz / D**2
        h = F + d * p
        hz = d * pz
        v = p * (1 - p)
        vz = pz * (1 - 2 * p)
        if mode == "conserve":
            den = 1 + 3 * y - 4 * z
            safe = np.where(z == 1, 1.0, den)
            v -= 4 * z * p * p / safe
            vz -= (
                4 * (p * p + 2 * z * p * pz) / safe
                - 4 * z * p * p * (3 * yz - 4) / safe**2
            )
    factor = d**2 / (rt * t)
    return (np.stack([g, h, v * factor]), np.stack([gz, hz, vz * factor]), gzz, p, y)


@dataclass(frozen=True)
class Network:
    mode: str
    crowd: bool

    def crust(self, sys, method="kohler"):
        c = replace(MAIN, response="off").crust(sys, method)
        if len(sys) < 3:
            return c
        return replace(c, model=Liquid(c.model, self))


@dataclass(frozen=True)
class Liquid:
    parent: object
    net: Network

    def __getattr__(self, k):
        return getattr(self.parent, k)

    def build(self, x, second=False):
        return Basis(self, np.asarray(x, float), second)

    def cells(self):
        for i, j, k in combinations(range(len(self.sys)), 3):
            a, b, c = [self.ids[p] for p in (i, j, k)]
            u = -KE * CRYSTAL[c] * (FIELD[a] - FIELD[b]) ** 2 / 6
            v = (
                strain(*[CODES.index(self.sys[p]) for p in (i, j, k)]) / 3
                if self.net.crowd
                else 0.0
            )
            yield i, j, k, u, v


def stability(x, h, t):
    if x.min() <= 0:
        raise ValueError("Interior samples only")
    y = np.sqrt(x)
    normal = outer(y, y)
    p = np.eye(x.shape[-1]) - normal
    k = h * normal / (R * np.asarray(t)[..., None, None])
    return np.linalg.eigvalsh(p @ k @ p + 50 * normal)[..., 0] + 1


class Basis:
    def __init__(self, m, x, second):
        self.m, self.x, self.second = m, x, second
        self.base = m.parent.build(x, second)
        self.last = None
        self.cells = []
        eye = np.eye(len(m.ids))
        for i, j, k, E, F in m.cells():
            a, b, z = [x[..., v] for v in (i, j, k)]
            w = 6 * a * b
            dw = 6 * (a[..., None] * eye[j] + b[..., None] * eye[i])
            self.cells.append((w, dw, 6 * sym(eye[i], eye[j]), z, eye[k], E, F))

    def correction(self, t):
        t = np.asarray(t)
        if self.last is not None and np.array_equal(self.last[0], t):
            return self.last[1:]
        val = grad = hess = 0.0
        for w, dw, ddw, z, e, E, F in self.cells:
            v, l, u, _, _ = cell(z, t, E, F, self.m.net.mode)
            a = z * v
            b = v + z * l
            val = val + w * a
            grad = grad + a[..., None] * dw + (w * b)[..., None] * e
            if self.second:
                hess = (
                    hess
                    + a[0, ..., None, None] * ddw
                    + b[0, ..., None, None] * sym(dw, e)
                    + (w * (2 * l[0] + z * u))[..., None, None] * outer(e, e)
                )
        self.last = (t.copy(), val, grad, hess)
        return self.last[1:]

    def bulk(self, t):
        a = self.base.bulk(t)
        b = self.correction(t)[0]
        return a + b.reshape((3,) + (1,) * (a.ndim - b.ndim) + b.shape[1:])

    def partials(self, t):
        v, b, _ = self.correction(t)
        return (
            self.base.partials(t)
            + v[..., None]
            + b
            - (self.x * b).sum(axis=-1, keepdims=True)
        )

    def hessian(self, t):
        h = np.einsum("i...,i...kl->...kl", fields(self.m.parent, t)[0], self.base.hess)
        if hasattr(self.base, "chain"):
            h += self.base.chain.calc(t)[2]
        return h + self.correction(t)[2]

    def curvature(self, t):
        return stability(self.x, self.hessian(t), t)


NETS = {
    m + ("_strain" if c else ""): Network(m, c)
    for m in ("fixed", "free", "conserve")
    for c in (False, True)
}

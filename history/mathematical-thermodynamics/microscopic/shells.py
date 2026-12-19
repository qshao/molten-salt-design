"""Constrained finite fluoride shell model. Energy in J/mol, x is the LiF fraction."""

import itertools
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from base import R, scale

# Unit vectors point to neighbors. The undistorted geometry has zero vector sum.
GEOM = {
    "line": [(1, 0, 0), (-1, 0, 0)],
    "tri": [(1, 0, 0), (-0.5, np.sqrt(0.75), 0), (-0.5, -np.sqrt(0.75), 0)],
    "tet": [(1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1)],
    "square": [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)],
    "oct": np.vstack([np.eye(3), -np.eye(3)]),
}
GEOM["tbp"] = GEOM["tri"] + [(0, 0, 1), (0, 0, -1)]
GEOM["prism"] = [(x, y, s * np.sqrt(0.75)) for x, y, _ in GEOM["tri"] for s in (-1, 1)]
PLANS = {
    "compact": ({"tri": 1.0}, {"tet": 0.9, "tbp": 0.1}),
    "planar": ({"tri": 1.0}, {"square": 0.9, "tbp": 0.1}),
    "wide": ({"line": 0.5, "tet": 0.5}, {"tri": 0.45, "tbp": 0.55}),
    "extreme": ({"line": 0.75, "oct": 0.25}, {"line": 0.475, "oct": 0.525}),
    "compactNa": ({"tri": 1.0}, {"tri": 0.2, "tet": 0.8}),
    "planarNa": ({"tri": 1.0}, {"tri": 0.2, "square": 0.8}),
    "wideNa": ({"line": 0.5, "tet": 0.5}, {"tri": 0.6, "tbp": 0.4}),
    "extremeNa": ({"line": 0.75, "oct": 0.25}, {"line": 0.55, "oct": 0.45}),
}
INDUCTION = {"K": scale(7.9, 1.85, 2.70), "Na": scale(7.9, 1.84, 2.20)}


@lru_cache(None)
def geometry(label):
    v = np.array(GEOM[label], float)
    v /= np.linalg.norm(v, axis=1)[:, None]
    assert np.linalg.norm(v.sum(axis=0)) < 1e-12
    bits = np.array(list(itertools.product([0, 1], repeat=len(v))))
    n = bits.sum(axis=1)
    y = ((bits @ v) ** 2).sum(axis=1)
    states, count = np.unique(np.c_[n, np.round(y, 13)], axis=0, return_counts=True)
    assert count.sum() == 2 ** len(v)
    return states[:, 0], states[:, 1], np.log(count)


class Shell:
    def __init__(self, plan="compact", custom=None):
        a, b = PLANS[plan] if custom is None else custom
        self.names = sorted(set(a) | set(b))
        self.d = np.array([len(GEOM[j]) for j in self.names])
        self.w1, self.w0 = [np.array([z.get(j, 0.0) for j in self.names]) for z in (a, b)]
        assert abs(self.w0.sum() - 1) < 1e-12 and abs(self.w1.sum() - 1) < 1e-12
        self.dw = self.w1 - self.w0
        self.z1 = self.d @ self.w1
        self.z0 = self.d @ self.w0
        self.n, self.y, self.lg = [
            np.concatenate(v) for v in zip(*(geometry(j) for j in self.names))
        ]
        self.idx = np.cumsum([0] + [len(geometry(j)[0]) for j in self.names])[:-1]
        self.block = np.repeat(np.arange(len(self.names)), np.diff(np.r_[self.idx, len(self.n)]))
        self.val = np.array(
            [
                self.n,
                self.y,
                self.n**2,
                self.n * self.y,
                self.y**2,
                ((self.n > 0) & (self.n < self.d[self.block])).astype(float),
            ]
        )

    def prob(self, a, b):
        v = self.lg + self.n * a + self.y * b
        mx = np.maximum.reduceat(v, self.idx)
        ex = np.exp(v - mx[self.block])
        norm = np.add.reduceat(ex, self.idx)
        return mx + np.log(norm), ex / norm[self.block]

    def stats(self, x, b):
        assert 0 < x < 1
        w = self.w0 + x * self.dw
        l = self.z1 * x
        d = w @ self.d
        q = l / d
        a0 = np.log(l / (self.z0 * (1 - x)))

        def excess(a):
            prob = self.prob(a, b)[1]
            return w @ np.add.reduceat(prob * self.n, self.idx) - l

        span = 1 + abs(b) * self.y.max()
        a = brentq(excess, a0 - span, a0 + span, xtol=2e-14)
        logz, prob = self.prob(a, b)
        n, y, n2, ny, y2, mix = np.add.reduceat(prob * self.val, self.idx, axis=1)
        V = w @ (n2 - n * n)
        W = w @ (y2 - y * y)
        C = w @ (ny - n * y)
        # Log partition subject to the Li contact constraint, relative to random.
        g = a * l - w @ logz - l * np.log(q) - (d - l) * np.log1p(-q)
        dg = self.z1 * (a - np.log(q)) + self.z0 * np.log1p(-q) - self.dw @ logz
        ddg = (self.z1 - self.dw @ n) ** 2 / V - self.z1 * self.z0 / (d * x * (1 - x))
        return np.array([g, w @ y, W - C * C / V, dg, ddg, w @ mix, a, W, V, C])

    def state(self, x, t, energy):
        r = self.stats(x, energy / (R * t))
        return r * np.array([R * t, -energy, energy**2 / (R * t * t), R * t, R * t, 1, 1, 1, 1, 1])

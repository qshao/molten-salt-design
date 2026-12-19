"""Mass-balanced three-site chloride correction with exactly inherited binary limits."""

from dataclasses import dataclass
from math import exp, expm1, log1p
import numpy as np
from scipy.optimize import brentq
from context42 import R, Model
from surfaces import Derivative
from chloride_phase42 import MODELS

E = 4350.0
TREF = 627.15


def trimer(x, t, kind, entropic):
    rt = R * t
    x = np.array(x)
    u = E / (R * (TREF if entropic else t))
    w = expm1(u)
    if kind == "linear":
        g = -2 * rt * u * np.prod(x)
        return Derivative(
            g, g / x, g * (1 - np.eye(3)) / np.outer(x, x), 0 if entropic else g, 0
        )
    if kind == "closed":
        # Decompose the statistical weight into an unbiased multinomial
        # plus a point mass at counts (1,1,1), with raw bonus w.
        def f(b):
            return b * (1 - b) ** 2 - 6 * w * np.prod(x - b / 3)

        b = brentq(f, 0.0, min(3 * min(x), 1 - 1e-8), xtol=1.0e-18)
        p = (x - b / 3) / (1 - b)
    else:
        p = x
    l = log1p(6 * w * np.prod(p))
    b = 1 - exp(-l)
    mean = 3 * (1 - b) * p + b
    h = 1 - 3 * p
    C = (1 - b) * (3 * (np.diag(p) - np.outer(p, p)) + b * np.outer(h, h))
    P = 6 * exp(u - l) * np.prod(p)
    Var = P * (1 - P)
    if kind == "closed":
        assert max(abs(mean - 3 * x)) < 1.0e-10
        inds = np.delete(np.arange(3), np.argmax(x))
        o = np.ix_(inds, inds)
        Q = np.linalg.inv(C[o])
        grad = np.log(p / x)
        g = x @ grad - l / 3
        H = -np.diag(1 / x)
        H[o] += 3 * Q
        v = P * (1 - mean[inds])
        Var -= v @ Q @ v
    else:
        assert kind == "free"
        g = -l / 3
        grad = -mean / (3 * x)
        H = (np.diag(mean / x**2) - C / np.outer(x, x)) / 3
    assert Var >= -1.0e-12
    return Derivative(
        g * rt,
        grad * rt,
        H * rt,
        0 if entropic else -E * P / 3,
        0 if entropic else E**2 * Var / (3 * R * t * t),
    )


@dataclass(frozen=True)
class Tri:
    kind: str
    entropic: bool

    def state(self, s, a, x, t):
        assert a == "Cl" and set(s) <= set("LNK")
        st = Model(keep=("radial", "block")).state(s, a, x, t)
        if s != "LNK" or self.kind == "none":
            return st
        return st + trimer(x, t, self.kind, self.entropic)

    def __call__(self, s, a, x, t):
        return self.state(s, a, x, t).mu(x) + R * t * np.log(x)


TRI = {
    "none": Tri("none", False),
    **{
        k + ("S" if e else "H"): Tri(k, e)
        for k in ["linear", "free", "closed"]
        for e in [False, True]
    },
}
MODELS.update(TRI)

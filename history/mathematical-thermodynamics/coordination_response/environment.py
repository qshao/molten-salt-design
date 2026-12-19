"""Availability of an ordering environment, retaining the equimolar free energy.

Local random mixing beyond an unlike contact is an explicit hypothesis.
Care is required in extrapolating the histograms to the binary and in
choosing how third-component labels participate.
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from probe import R
from sharing import spin, CENTRAL
from population import P, CENTER, SUPPORT, GAP, TSTAR, FIXED, TILT, trends, Model


@dataclass(frozen=True)
class Environment:
    name: str
    base: Model = FIXED
    rule: str = "averaged"
    sampling: str = "bond"
    labels: str = "random"
    extra_pair: bool = False
    anchored: bool = False

    def __post_init__(self):
        if self.base.relax:
            raise ValueError("This test holds the contact weights external")
        if self.rule not in ("averaged", "partition", "field", "rms_field", "additive"):
            raise ValueError("Unknown average")
        if self.sampling not in ("bond", "center", "frozen"):
            raise ValueError("Unknown sample")
        if self.labels not in ("random", "weighted", "Na_bridge"):
            raise ValueError("Unknown labels")
        if self.anchored and self.base != FIXED:
            raise ValueError("Anchor assumes fixed contact weights")

    @property
    def count(self):
        return self.base.count


BOND = Environment("bond")
CENTERED = Environment("center", sampling="center")
SUM = Environment("partition", rule="partition")
COUPLED = Environment("tilt_bond", base=TILT)
FROZEN = Environment("frozen_bond", sampling="frozen")
SHARED = Environment("shared_face", extra_pair=True)
LABELS = Environment("weighted", labels="weighted")
BRIDGE = Environment("Na_bridge", labels="Na_bridge")
FIELD = Environment("field", rule="field")
WEIGHT = Environment("weighted_field", rule="field", labels="weighted")
RMS = Environment("rms_field", rule="rms_field")
RMSW = Environment("rms_weighted", rule="rms_field", labels="weighted")
ADD = Environment("additive", rule="additive")
ADDW = Environment("add_weighted", rule="additive", labels="weighted")
ADDT = Environment("add_temperature", rule="additive", labels="weighted", base=TILT)
ANCHOR_T = 764.976822  # Same low-temperature Gibbs reference used for calibration
ANCHOR = Environment("anchored_field", rule="field", labels="weighted", anchored=True)
ANCHOR_ADD = Environment("anchored_add", rule="additive", labels="weighted", anchored=True)
STATIC_ANCHOR = Environment(
    "anchored_frozen", rule="field", labels="weighted", sampling="frozen", anchored=True
)
CENTER_ANCHOR = Environment(
    "anchored_center", rule="field", labels="weighted", sampling="center", anchored=True
)
REPEAT_ANCHOR = Environment(
    "anchored_shared", rule="field", labels="weighted", extra_pair=True, anchored=True
)
RANDOM_ANCHOR = Environment("anchored_random", rule="field", anchored=True)
VARIANTS = (
    STATIC_ANCHOR,
    CENTER_ANCHOR,
    REPEAT_ANCHOR,
    RANDOM_ANCHOR,
    ANCHOR,
    ANCHOR_ADD,
    ADD,
    ADDW,
    ADDT,
    BOND,
    SUM,
    CENTERED,
    COUPLED,
    FROZEN,
    SHARED,
    LABELS,
    BRIDGE,
    FIELD,
    WEIGHT,
    RMS,
    RMSW,
)


def order(t, params=CENTRAL):
    _, h, j = params
    m, y, v, d = spin(t, h, j)
    f = R * (j * m * m / 2 - t * np.log(np.cosh(y)))
    e = -R * (h * m + j * m * m / 2)
    cp = R * y * y * v / d
    return f, e, cp


@lru_cache(maxsize=2048)
def distribution(t, model):
    """Probabilities over remaining paths and first two log derivatives."""
    gap = GAP if model.sampling != "frozen" else GAP * 0
    p = P * np.exp(gap[:, None] * (1 / TSTAR - 1 / t) * CENTER)
    if model.sampling != "center":
        p *= SUPPORT
    p /= p.sum(axis=1, keepdims=True)
    q = gap[:, None] * SUPPORT / t
    u = q - (p * q).sum(axis=1, keepdims=True)
    dp = p * u
    ddp = p * (u * u - u - (p * u * u).sum(axis=1, keepdims=True))

    def pair(a, b):
        return np.convolve(a[0], b[2])

    c = np.array(
        [pair(p, p), pair(dp, p) + pair(p, dp), pair(ddp, p) + 2 * pair(dp, dp) + pair(p, ddp)]
    )
    c = c[:, c[0] > 0]
    n = np.arange(c.shape[1]) + 6 - 2 * int(model.extra_pair)
    assert n[-1] == (11 if model.extra_pair else 13)
    return n, c


class Jet:
    """Scalar field with gradient and Hessian in ln T and three amounts."""

    __array_priority__ = 1000

    def __init__(self, v, d=0.0, h=0.0):
        self.v = np.asarray(v)
        self.d = np.broadcast_to(d, self.v.shape + (4,))
        self.h = np.broadcast_to(h, self.v.shape + (4, 4))

    @classmethod
    def thermal(cls, v, d, dd):
        return cls(v, np.asarray(d)[..., None] * E0, np.asarray(dd)[..., None, None] * E00)

    def __add__(self, o):
        if isinstance(o, Jet):
            return Jet(self.v + o.v, self.d + o.d, self.h + o.h)
        return Jet(self.v + o, self.d, self.h)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.d, -self.h)

    def __sub__(self, o):
        return self + -o

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, Jet):
            a = np.asarray(o)
            return Jet(self.v * a, self.d * a[..., None], self.h * a[..., None, None])
        v = self.v * o.v
        a, b = self.v[..., None], o.v[..., None]
        d = a * o.d + b * self.d
        h = a[..., None] * o.h + b[..., None] * self.h
        cross = self.d[..., None] * o.d[..., None, :]
        return Jet(v, d, h + cross + cross.swapaxes(-1, -2))

    __rmul__ = __mul__

    def composition(self, g, f, s):
        return Jet(
            g,
            f[..., None] * self.d,
            f[..., None, None] * self.h
            + s[..., None, None] * self.d[..., None] * self.d[..., None, :],
        )

    def inverse(self):
        y = 1 / self.v
        return self.composition(y, -y * y, 2 * y**3)

    def __truediv__(self, o):
        return self * (o.inverse() if isinstance(o, Jet) else 1 / o)

    def expm1(self):
        return self.composition(np.expm1(self.v), np.exp(self.v), np.exp(self.v))

    def log1p(self):
        y = 1 / (1 + self.v)
        return self.composition(np.log1p(self.v), y, -y * y)


E0 = np.eye(4)[0]
E00 = np.outer(E0, E0)


def generating(x, n, c):
    """E[x^N] on [0,1], regular even at zero since all path counts >=2."""
    z = x.v[..., None]
    g = z**n
    a = n * z ** (n - 1)
    b = n * (n - 1) * z ** (n - 2)
    y = x.composition(g @ c[0], a @ c[0], b @ c[0])
    mixed = (a @ c[1])[..., None, None] * x.d[..., None] * E0
    return Jet(
        y.v,
        y.d + (g @ c[1])[..., None] * E0,
        y.h + (g @ c[2])[..., None, None] * E00 + mixed + mixed.swapaxes(-1, -2),
    )


def spin_limit(t, h, j):
    h = np.asarray(h)
    if np.any(h < -1.0e-11):
        raise ValueError("Negative activation")
    # Positive one-sided equilibrium. The m=0 branch at and above J
    # has zero first field derivative. Below J take the positive root.
    empty = h <= 0
    h = np.maximum(h, 0)
    if np.min(h) > 0.01:
        try:
            return spin(t, h, j)
        except ArithmeticError:
            pass  # near criticality use safeguarded bisection below
    lo, hi = np.zeros_like(h), np.ones_like(h)
    for _ in range(76):
        m = (lo + hi) / 2
        # Solve T atanh(m)-Jm=h. Avoid cancellation in atanh(m)-m
        # at tiny fields and exactly at the critical temperature.
        if np.any(m < 0.05):
            u = m * m
            small = (
                m
                * u
                * (
                    1 / 3
                    + u * (1 / 5 + u * (1 / 7 + u * (1 / 9 + u * (1 / 11 + u * (1 / 13 + u / 15)))))
                )
            )
            rem = np.where(m < 0.05, small, np.arctanh(m) - m)
            up = (t - j) * m + t * rem < h
        else:
            up = np.tanh((h + j * m) / t) > m
        lo, hi = np.where(up, m, lo), np.where(up, hi, m)
    m = np.where(empty & (t >= j), 0.0, (lo + hi) / 2)
    y = (h + j * m) / t
    v = 1 - m * m
    # At the critical face the isolated second derivative is undefined.
    # This placeholder multiplies exactly zero in the extensive correction.
    d = np.where(empty & (t == j), 1.0, ((t - j) + j * m * m) / t)
    if np.any(d <= 0):
        raise ArithmeticError("Unresolved near-critical spin branch")
    return m, y, v, d


def field_energy(t, bias, j):
    # Exact Hessian of F(T,h(T,x)), including the ordering susceptibility.
    # The product by the missing contact fraction annihilates the
    # divergent second derivative of the field term at that face.
    h = np.maximum(bias.v, 0.0)
    m, y, v, d = spin_limit(t, h, j)
    f = R * (j * m * m / 2 - t * np.log(np.cosh(y)))
    e = -R * (h * m + j * m * m / 2)
    cp = R * y * y * v / d
    g = Jet.thermal(f, f - e, f - e - t * cp)
    cross = E0[:, None] * bias.d[..., None, :]
    return Jet(
        f,
        g.d - (R * m)[..., None] * bias.d,
        g.h
        - (R * m)[..., None, None] * bias.h
        + (R * y * v / d)[..., None, None] * (cross + cross.swapaxes(-1, -2))
        - (R * v / (t * d))[..., None, None] * bias.d[..., None] * bias.d[..., None, :],
    )


def correction(x, t, model, params=CENTRAL):
    """Extensive contribution at total amount one. Retain all amount derivatives."""
    f, e, cp = order(t, params)
    spin_g = Jet.thermal(f, f - e, f - e - t * cp)
    rt = Jet.thermal(R * t, R * t, R * t)
    ni = [Jet(x[..., i], np.eye(4)[i + 1]) for i in range(3)]
    w = [Jet.thermal(*v) for v in zip(*trends(t, model.base))]
    dw = sum(a * b for a, b in zip(ni, w))
    rho = 2 * (w[0] + w[2]) * ni[0] * ni[2] / dw
    n, c = distribution(t, model)

    def gen(y):
        return generating(y, n, c)

    if model.labels == "weighted":
        a, b, k = [a * b / dw for a, b in zip(ni, w)]
        a0 = w[0] / (w[0] + w[2])
    else:
        total = sum(ni)
        a, b, k = [v / total for v in ni]
        a0 = Jet(0.5)
    if model.labels == "Na_bridge":
        a, k, b = a + b * 0.5, k + b * 0.5, Jet(0.0)
    available = 1 - gen(1 - a) - gen(1 - k) + gen(b)
    normal = 1 - gen(a0) - gen(1 - a0)
    excess = available / normal - 1
    if model.rule == "averaged":
        shift = spin_g * excess
    elif model.rule in ("field", "rms_field", "additive"):
        _, h, j = params
        # The local bias h_eff changes but J remains the same.
        # At the boundary no mixed contacts exist. Below J the right
        # derivative follows the positive zero-field limit.
        coverage = available / normal
        if model.rule == "additive":
            # One reinforcing bias for each represented cation type.
            # The union (at least one active continuation) has probability 1-gen(b).
            coverage = (available + 1 - gen(b)) / (normal + 1)
        if model.rule == "rms_field":
            # Two equipowered, uncorrelated sources, one requiring a mixed shell.
            y = np.sqrt((1 + coverage.v) / 2)
            coverage = coverage.composition(y, 0.25 / y, -0.0625 / y**3)
        new = coverage * h
        shift = field_energy(t, new, j) - spin_g
    else:
        shift = -rt * (-excess * (spin_g / rt).expm1()).log1p()
    return rho * shift


def apply(x, t, model, st):
    c = correction(x, t, model)
    if model.anchored:
        ref = correction(x, ANCHOR_T, model)
        factor = t / ANCHOR_T
        st.g -= factor * ref.v
        st.mu -= factor * ref.d[..., 1:]
        st.xx -= factor * ref.h[..., 1:, 1:]
    st.g += c.v
    st.h += c.v - c.d[..., 0]
    st.cp += (c.d[..., 0] - c.h[..., 0, 0]) / t
    st.mu += c.d[..., 1:]
    st.partial_h += c.d[..., 1:] - c.h[..., 0, 1:]
    st.xx += c.h[..., 1:, 1:]
    return st

"""A differentiable basis for a common-anion liquid with known binary edges.

Rows during construction are (..., n) batches. Thermal scalars can be a
single temperature or an array broadcastable to the batch shape. Use only
active components. A binary can be restricted by using the same parent
basis with zero mole amounts on the omitted coordinates.
"""

from dataclasses import dataclass
from itertools import combinations
from functools import cached_property
import numpy as np
from base28 import R
from base27 import CENTRAL, FLINAK
from junctions28 import energy, candidate
from induction import ht, core, thermo, pivots, VOL
from lattice import ELEC

MASS = np.array([25.938, 41.988, 58.097, 104.466, 151.904])
METHODS = ("kohler", "mugg", "first", "last", "radius", "volume", "optical")
SYSTEMS = {
    "LN": (0, 1),
    "LK": (0, 2),
    "LR": (0, 3),
    "LC": (0, 4),
    "NK": (1, 2),
    "NR": (1, 3),
    "NC": (1, 4),
    "KR": (2, 3),
    "KC": (2, 4),
    "RC": (3, 4),
    "LNK": (0, 1, 2),
    "LNR": (0, 1, 3),
    "LKR": (0, 2, 3),
    "NKR": (1, 2, 3),
    "LNC": (0, 1, 4),
    "LKC": (0, 2, 4),
    "NKC": (1, 2, 4),
    "LNKC": (0, 1, 2, 4),
}
FIELD = np.array([64.183, 73.036, 70.485, ht.PURE[3], 70.56])
A_K = 0.08373576521193578
U_K = {"rotor": -2069.369581504753, "axis": CENTRAL[0]}
STATIC = {
    "LN": -7381.0,
    "NK": -355.0,
    "NR": 375.0,
    "NC": 2314.0,
    "KR": 360.0,
    "RC": 0.0,
    "KC": 2028.0,
}
COST = {
    "LN": 2.169,
    "NK": 2.541,
    "NR": 2.658 - 4.14 * 0.5 + 4.702 * 0.25,
    "NC": 0.0,
    "KR": 0.0,
    "RC": 0.0,
    "KC": 0.0,
}
STATIC_MODE = ("classic", "flat")
A_RADIUS = (np.sqrt(ht.RAD[2]) - np.sqrt(ht.RAD[0])) / (
    np.sqrt(ht.RAD[2]) + np.sqrt(ht.RAD[0])
)
REP = (STATIC["NC"] + STATIC["KC"]) / 2.0
MONO = {"legacy": "axis", "vector": "rotor", "root": "rotor", "budget": "rotor"}


@dataclass(frozen=True)
class Mix:
    sys: str
    law: str = "vector"
    method: str = "kohler"
    size: str = "edge"
    rule: str = "noise"
    mode: str = "screen_axial"
    nc: str = "SP"
    response: str = "off"
    host: bool = False

    def __post_init__(self):
        if self.method not in METHODS or self.size not in (
            "edge",
            "compact",
            "uniform",
            "short",
            "classic",
            "lean",
            "shell",
            "linear",
            "flat",
            "bridge",
            "common",
        ):
            raise ValueError(self)
        if self.law not in MONO:
            raise ValueError(self)
        if self.count > 10:
            raise ValueError(f"{self} has {self.count} coefficients")

    @property
    def ids(self):
        return SYSTEMS[self.sys]

    @cached_property
    def edges(self):
        return ["".join(k) for k in combinations(self.sys, 2)]

    @property
    def count(self):
        """Count the independent continuous constants, with h,J shared by Li–K and Li–M."""
        n = 0
        ordered = False
        for tag in self.edges:
            if tag in ("LC", "LR"):
                n += (
                    {"compact": 1, "linear": 2, "bridge": 2}.get(self.size, 3)
                    if tag == "LC"
                    else 5
                )
                ordered = ordered or self.size not in STATIC_MODE
            elif tag == "LK":
                if self.size in STATIC_MODE:
                    n += 2
                else:
                    n += 1 + (self.size not in ("uniform", "shell", "bridge", "common"))
                    ordered = True
            else:
                n += weak_count(tag, self.sys, self.size, self.nc)
        if (
            self.size in ("shell", "linear", "flat", "bridge", "common")
            and "KC" in self.edges
            and "NC" in self.edges
        ):
            n -= 1
        if self.size == "common" and "LN" in self.edges and "NK" in self.edges:
            n -= 1
        return n + 2 * ordered + int(self.host and "LNK" in self.sys)

    def edge(self, ref="SP", middle="carry"):
        j = self.ids[-1]
        if j not in (3, 4) or self.ids[0] != 0:
            return None
        if self.size in STATIC_MODE:
            from binary import inherited

            return inherited(j, "old", "base", ref, middle)
        if j == 4 and self.size in ("compact", "linear", "bridge"):
            from binary import Edge
            from junctions28 import Site

            tb = ht.REF[j][0]
            u = ht.prior(j, 0.5, tb)[1]

            def folded(x):
                b = Site(self.rule, self.mode).value(0, j, x)
                a = 4 * x * (1 - x)
                if self.size in ("linear", "bridge"):
                    a = x * (1 - x) * (-11050.0 - 7450 * x) / u

                def curve(t):
                    g, h, c = fields(self, t)[:, 3]
                    return a * (u + g) + b * t, a * (u + h), a * c

                return curve

            return Edge(j, self.law + "_" + self.size, folded, ref, middle)
        return candidate(j, self.law, self.rule, self.mode, ref, middle)

    def build(self, x, second=False):
        return Basis(self, np.asarray(x, float), second)

    def cp(self, ref):
        return (ht.PURE if ref == "SP" else FIELD)[list(self.ids)]


def weak(tag, sys, size):
    """Return constant H and -S and optional linear/quadratic terms in partner fraction."""
    h, b = STATIC[tag], COST[tag]
    if size == "common" and tag in ("LN", "NK"):
        b = 0.5 * (COST["LN"] + COST["NK"])
    if size in ("shell", "linear", "flat", "bridge", "common"):
        if tag in ("NC", "KC"):
            return (REP,)
        if tag == "NK":
            return (0.0, b)
    if size == "uniform" and tag in ("NC", "KC"):
        return ()
    if tag in ("KR", "KC", "RC"):
        return (h,)
    if size == "compact":
        return (h, b) if tag == "LN" else (h,)
    if size == "uniform":
        return (h, b)
    if tag == "NR" and (sys == "LNR" or size == "lean"):
        return (0.0, b)  # H fixed to zero, S retained
    if tag == "NR" and size != "short":
        return (375.0, 2.658, 0.0, -4.14, 4.702)
    if tag == "NC":
        return (h,) if size == "short" else (955.0, 0.0, 2718.0)
    if tag == "LN" and sys == "LN" and size == "edge":
        return (-7565.0, 1.607, 368.0, 1.124)
    return h, b


def weak_count(tag, sys, size, nc):
    if tag == "RC":
        return 0
    if size in ("shell", "linear", "flat", "bridge", "common") and tag in (
        "NC",
        "KC",
        "NK",
    ):
        return 1
    if size == "uniform" and tag in ("NC", "KC"):
        return 0
    if tag == "NC" and nc.startswith("zero"):
        return 0
    if tag in ("KR", "KC"):
        return 1
    if size == "compact" and tag != "LN":
        return 1
    if tag == "NR" and (sys == "LNR" or size == "lean") and size != "uniform":
        return 1
    if tag == "NR" and size not in ("uniform", "short"):
        return 4
    if tag == "NC" and size == "short":
        return 1
    if tag == "LN" and sys == "LN" and size == "edge":
        return 4
    return 2


def shape_weak(tag, sys, size, r):
    # r is the fraction of the first listed ion onto the edge.
    c = weak(tag, sys, size)
    H, B, H1, B1, B2 = (*c, *([0.0] * (5 - len(c))))
    if tag == "NC":
        return H + H1 * r, 0 * r
    return H + H1 * (1 - r), B + B1 * (1 - r) + B2 * (1 - r) ** 2


def edge_at(m, tag, r):
    """Return composition weights of (1,T, core_LK, corrected_heavy) after removing r(1-r)."""
    z = 0.0 * r
    if tag in STATIC:
        h, b = shape_weak(tag, m.sys, m.size, r)
        if tag == "NC" and m.nc != "SP" and m.size != "uniform":
            from shell_entropy import Mechanism

            anchor, channel, descriptor = m.nc.split("_")
            if anchor == "zero":
                h = z
            elif anchor != "SP":
                raise ValueError(m.nc)
            if channel != "none":
                b = Mechanism(descriptor, channel).value(1, 4, r) / (r * (1 - r))
        return np.stack((h, b, z, z))
    if tag == "LK":
        if m.size in STATIC_MODE:
            return np.stack((z + (-19251 - 1205 * 0.5 + 4732 * 0.25), z + 2.948, z, z))
        asym = A_RADIUS if m.size in ("shell", "bridge", "common") else A_K
        den = 1.0 if m.size == "uniform" else 1 - asym * (2 * r - 1)
        f = (4 + z) / den
        return np.stack((U_K[MONO[m.law]] * f, z, f, z))
    j = SYSTEMS[tag][1]
    x = r
    if j == 3:
        h = -17155.0 - 6275 * x
        b = 22.166 - 49.002 * (1 - x) + 33.980 * (1 - x) ** 2
    else:
        h = -11050.0 - 7450 * x - 5525 * x * (1 - x)
        b = z
    if m.size in ("linear", "bridge") and j == 4:
        h = -11050.0 - 7450 * x
    if m.size == "compact" and j == 4:
        h = z + 4 * ht.prior(j, 0.5, 0.0)[1]
    if m.size in STATIC_MODE:
        return np.stack((h, b, z, z))
    # At Tb the thermal generator vanishes, so the remainder is exactly the entropy cost.
    # Construct it directly to keep the compact equimolar H everywhere on this edge.
    from junctions28 import Site, weighted
    from induction import MELT, LI

    key, n, s = energy(j, m.law)
    a = h / ht.prior(j, 0.5, 0.0)[1]
    if j == 4:
        b = Site(m.rule, m.mode).value(0, j, r) / (r * (1 - r))
    else:
        p, _ = weighted(r, 3, m.rule)
        g0, h0 = pivots(3, key, s)
        tb = ht.REF[3][0]

        def q(t):
            return n * ((g0 - h0) / tb - (thermo(3, key, t, s)[0] - h0) / t)

        b = b + (1 - 2 * p) ** 2 * a * (x * q(LI) + (1 - x) * q(MELT[3]))
    return np.stack((h, b, z, a))


def maps(m, tag):
    """r=(A dot x)/(B dot x) homogeneous of degree zero."""
    i, j = SYSTEMS[tag]
    ids = list(m.ids)
    a = np.zeros(len(ids))
    b = np.ones(len(ids))
    if m.method == "kohler":
        b *= 0
    if m.method == "last":
        a += 1  # other components join the first ion
    if m.method == "mugg":
        a += 0.5
    if m.method in ("radius", "volume", "optical"):
        d = {"radius": ht.RAD, "volume": VOL, "optical": ELEC}[m.method]
        a = np.clip((d[j] - d[ids]) / (d[j] - d[i]), 0, 1)
    u, v = ids.index(i), ids.index(j)
    a[u], a[v] = 1.0, 0.0
    b[u], b[v] = 1.0, 1.0
    return a, b, u, v


def pair(m, tag, x, second):
    """Composition derivatives of the homogeneous extension on mole fractions."""
    a, b, i, j = maps(m, tag)
    d = x @ b
    if second and np.any(d <= 0):
        raise ValueError("No unique second derivative of an absent Kohler pair")
    d = np.where(d > 0, d, 1.0)
    r = (x @ a) / d
    # 5-point centered derivatives of the residual edge coefficient. Analytic chain rule
    # with a floating-point-safe step for analytic continuations near the endpoints.
    step = 3.0e-4
    rr = r[..., None] + step * np.arange(-2, 3)
    # Only the Cs entropy divides by r(1-r). Evaluate exact endpoints as limits.
    mask = (abs(rr) < 1.0e-10) | (abs(rr - 1) < 1.0e-10)
    v = edge_at(m, tag, np.where(mask, 0.5, rr))
    if mask.any():
        lim = np.where(rr < 0.5, 0.0, 1.0)
        e = 2.0e-5
        yy = sum(
            c * edge_at(m, tag, lim + e * offset)
            for c, offset in ((2 / 3, -1), (2 / 3, 1), (-1 / 6, -2), (-1 / 6, 2))
        )
        v = np.where(mask[None], yy, v)
    g = v[..., 2]
    f = (v[..., 0] - v[..., 4] + 8 * (v[..., 3] - v[..., 1])) / (12 * step)
    grad = (a - r[..., None] * b) / d[..., None]
    ei, ej = np.eye(len(a))[[i, j]]
    w = x[..., i] * x[..., j]
    dw = x[..., i, None] * ej + x[..., j, None] * ei
    y = w * g
    dy = dw * g[..., None] + grad * (w * f)[..., None]
    if m.response != "off" and len(m.sys) >= 3:
        from fields28 import residual

        u, du, ku_r = residual(m, tag, x, second)
        y[0] += u
        dy[0] += du
    if tag == "LK" and m.host and "LNK" in m.sys:
        from fields28 import multinomial

        u, du, ku = multinomial(m, x, (1, 1, 3), 20 * R * FLINAK.motif[1], second)
        y[1] += u
        dy[1] += du
    if not second:
        return y, dy, None
    ff = (16 * (v[..., 1] + v[..., 3]) - 30 * g - v[..., 4] - v[..., 0]) / (
        12 * step**2
    )

    def outer(u, v):
        return u[..., None] * v[..., None, :]

    def sym(u, v):
        return outer(u, v) + outer(v, u)

    hess = (
        sym(ei, ej) * g[..., None, None]
        + sym(dw - w[..., None] * b / d[..., None], grad) * f[..., None, None]
        + outer(grad, grad) * (w * ff)[..., None, None]
    )
    if m.response != "off" and len(m.sys) >= 3:
        hess[0] += ku_r
    if tag == "LK" and m.host and "LNK" in m.sys:
        hess[1] += ku
    return y, dy, hess


def fields(m, t):
    """Basis functions G, H and Cp, including the two integration constants."""
    t = np.asarray(t, float)
    if hasattr(m, "par"):
        t = np.broadcast_arrays(t, m.par[1])[0]
    z = np.zeros_like(t)
    a = np.stack((z + 1, z + 1, z))
    b = np.stack((t, z, z))
    c = np.zeros_like(a)
    d = np.zeros_like(a)
    if m.size not in STATIC_MODE:
        if "LK" in m.edges:
            c = core(MONO[m.law], t)
        j = m.ids[-1]
        if j in (3, 4) and m.ids[0] == 0:
            key, n, s = energy(j, m.law)
            g0, h0 = pivots(j, key, s)
            g, u, k = thermo(j, key, t, s)
            if hasattr(m, "par"):
                from path28 import axis

                g, u, k = axis(t, m.par)
                g0 = axis(ht.REF[j][0], m.par)[0]
                h0 = axis(ht.REF[j][1], m.par)[1]

            d = n * np.stack([g - h0 - t * (g0 - h0) / ht.REF[j][0], u - h0, k])
    return np.stack((a, b, c, d), axis=1)


class Basis:
    def __init__(self, m, x, second):
        if (
            x.shape[-1] != len(m.ids)
            or x.min() < -1.0e-10
            or np.max(abs(x.sum(axis=-1) - 1)) > 1.0e-9
        ):
            raise ValueError(x)
        self.x = x
        self.m = m
        terms = [pair(m, tag, x, second) for tag in m.edges]
        self.val = sum(q[0] for q in terms)
        g = sum(q[1] for q in terms)
        self.partial = self.val[..., None] + g - (g * x).sum(axis=-1, keepdims=True)
        self.hess = sum(q[2] for q in terms) if second else None

    def bulk(self, t):
        return np.einsum("ij...,j...->i...", fields(self.m, t), self.val)

    def partials(self, t):
        return np.einsum("ij...,j...k->i...k", fields(self.m, t), self.partial)

    def curvature(self, t):
        """Minimum total curvature relative to ideal mixing, simplex tangent."""
        if self.hess is None or self.x.min() <= 0:
            raise ValueError("Require an interior point and second=True")
        h = np.einsum("i...,i...kl->...kl", fields(self.m, t)[0], self.hess)
        # Project Hessian scaled by ideal metric. Remove normal using a large eigenvalue.
        y = np.sqrt(self.x)
        normal = y[..., None] * y[..., None, :]
        tangent = np.eye(len(self.m.ids)) - normal
        k = (h * normal) / (R * np.asarray(t)[..., None, None])
        return np.linalg.eigvalsh(tangent @ k @ tangent + 50 * normal)[..., 0] + 1.0

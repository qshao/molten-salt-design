"""Fixed-composition tests of a homogeneous liquid against line compounds.
State order for all potentials is G, H, Cp per mole of component salts.
"""

from dataclasses import dataclass
import numpy as np
from scipy.optimize import root
from base28 import R
from phase_reference import fusion, compound_sp, compound_d
import heavy_transfer as ht
import transfer_laws as tr
from imbalance import correction

SOLIDS = np.array([1.0, 0.0, 0.5])


@dataclass(frozen=True)
class Edge:
    j: int
    label: str
    excess: object  # excess(x) returns callable at(T), where x is LiF
    ref: str = "SP"
    middle: str = "carry"

    def __post_init__(self):
        if self.middle not in (
            "carry",
            "fixed",
            "D",
            "a",
            "b",
            "parallel",
            "NK",
            "A4",
            "D_match",
            "D_parallel",
        ):
            raise ValueError(self.middle)
        if self.j != 4 and self.middle not in ("carry", "fixed", "parallel", "A4"):
            raise ValueError(self.j)

    def shift(self):
        """Extend a changed reference to the solid as a constant entropy."""
        t = ht.REF[self.j][0]
        dg = self.excess(np.asarray(0.5))(t)[0] - ht.prior(self.j, 0.5, t)[0]
        return dg / t

    def standard(self):
        j = self.j
        u = self.shift() if self.middle in ("carry", "D_match") else 0.0
        if self.middle == "D_match":
            tb = ht.REF[j][0]
            u += (compound_d(tb)[0] - compound_sp(j, tb)[0]) / tb

        def at(t):
            t = np.asarray(t)
            if self.middle == "A4":
                a, b = (22300, 18.011) if j == 4 else (18811, 14.093)
                c = np.stack([a - b * t, a + 0 * t, 0 * t])
            elif self.middle == "D_match":
                # Keep the original equimolar liquid-to-solid free-energy gap
                # at Tb exactly, use D enthalpy. No fit to invariant readings.
                c = compound_d(t) - np.stack([u * t, 0 * t, 0 * t])
            elif self.middle == "D_parallel":
                c = (
                    compound_d(t)
                    + sum(fusion(i, t, self.ref) - fusion(i, t, "D") for i in (0, j))
                    / 2
                )
            elif self.middle in ("D", "a", "b"):
                c = compound_d(t, "min" if self.middle == "D" else self.middle)
            elif self.middle == "NK":
                # Strict sum of pure-solid heat capacities throughout.
                # Values of H and S of each allotrope at 298.15 K from Table 1.
                c = (fusion(0, t, "D") + fusion(4, t, "D")) / 2
                h, s = 3119 / 2, -2.24 / 2
                # pure solids minus compound. alpha's H is more negative
                h = h - 500.0 * (t > 1000 / 1.33)
                s = s - 0.665 * (t > 1000 / 1.33)
                c = c + np.stack([h - t * s, h, 0 * t])
            else:
                c = compound_sp(j, t) - np.stack([u * t, 0 * t, 0 * t])
                if self.middle == "parallel":
                    c = (
                        c
                        + sum(
                            fusion(i, t, self.ref) - fusion(i, t, "SP") for i in (0, j)
                        )
                        / 2
                    )
            return np.stack([fusion(0, t, self.ref), fusion(j, t, self.ref), c])

        return at

    def probe(self, x, step=2.0e-4):
        x = np.asarray(x, float)
        if np.any((x <= 2 * step) | (x >= 1 - 2 * step)):
            raise ValueError("Composition too close to an endpoint")
        at = self.excess(x[..., None] + np.arange(-2, 3) * step)
        ref = self.standard()

        def state(t, full=False):
            t = np.asarray(t, float)
            f = np.array(at(t[..., None]))
            d = (f[..., 0] - 8 * f[..., 1] + 8 * f[..., 3] - f[..., 4]) / (12 * step)
            g = f[..., 2]
            a, b = g + (1 - x) * d, g - x * d
            terms = np.stack([a, b, (a + b) / 2])
            ideal = np.stack([np.log(x), np.log1p(-x)])
            ideal = np.concatenate((ideal, ideal.mean(axis=0, keepdims=True)))
            ideal = ideal.reshape((3,) + (1,) * (terms.ndim - ideal.ndim - 1) + x.shape)
            terms[:, 0] += R * t * ideal
            shift = ref(t)
            shift = shift.reshape(3, 3, *([1] * (terms.ndim - shift.ndim)), *t.shape)
            drives = terms + shift
            if not full:
                return drives[:, 0]
            gz = f[0]
            d2 = (
                -gz[..., 0]
                + 16 * gz[..., 1]
                - 30 * gz[..., 2]
                + 16 * gz[..., 3]
                - gz[..., 4]
            ) / (12 * step**2)
            curv = d2 + R * t / (x * (1 - x))
            return drives, g, d, curv

        return state


def inherited(j, key="coherent", entropy="supply_local", ref="SP", middle="carry"):
    def excess(x):
        q = correction(j, key, x, entropy)
        at = tr.surface(j, x, key)

        def val(t):
            g, h, c = at(t)
            return g + t * q, h, c

        return val

    return Edge(j, key + "_" + entropy, excess, ref, middle)


def solve(probe, lower=610, upper=1350, iterations=34):
    """Highest crossing for a normal monotone sign pattern, checked separately."""
    f0 = probe(float(lower)).max(axis=0)
    f1 = probe(float(upper)).max(axis=0)
    if f0.min() < 0 or f1.max() > 0:
        raise ValueError(("outside bracket", f0.min(), f1.max()))
    a = lower
    b = upper
    for _ in range(iterations):
        t = (a + b) / 2
        pos = probe(t).max(axis=0) > 0
        a = np.where(pos, t, a)
        b = np.where(pos, b, t)
    t = (a + b) / 2
    d, g, p, k = probe(t, True)
    s = np.argmax(d[:, 0], axis=0)
    latent = np.take_along_axis(d[:, 1], s[None, ...], axis=0)[0]
    return t, s, latent, k, g, p, d


def liquidus(edge, x, step=2.0e-4, **kwargs):
    calc = edge.probe(x, step)
    t, s, h, k, *_ = solve(calc, **kwargs)
    slope = t * (SOLIDS[s] - x) * k / h
    return t, s, h, k, slope


def contact(edge, i, guess=None):
    """Solve two liquid-solid equalities. Always report the third drive."""
    if guess is None:
        guess = [0.52 if i == 0 else 0.40, 760.0]

    def eq(z):
        return edge.probe(z[0])(z[1])[[i, 2]]

    r = root(eq, guess, tol=1.0e-9)
    x, t = r.x
    if max(abs(r.fun)) > 1e-4 or not (550 < t < 1000 and 0.05 < x < 0.95):
        raise ValueError((edge, r.message, r.x, r.fun))
    d, _, _, k = edge.probe(x)(t, True)
    v = d[1 - i, 0]
    kind = "eutectic" if (x - 0.5) * (SOLIDS[i] - 0.5) > 0 else "peritectic"
    return x, t, kind if v < 1.0e-5 else "buried", v, d[i, 1], d[2, 1], k


def direct_contact(edge):
    def eq(z):
        return edge.probe(z[0])(z[1])[:2]

    r = root(eq, [0.48, 750.0], tol=1.0e-9)
    if max(abs(r.fun)) > 1e-4:
        raise ValueError(r)
    x, t = r.x
    d = edge.probe(x)(t)[2]
    return x, t, d

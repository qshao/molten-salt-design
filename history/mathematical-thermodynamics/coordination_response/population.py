"""A molecular hypothesis for relative changes of coordination.

The input histogram, pure density and structural scale come from three
different physical settings. These are sensitivity models, without a claim
that the data measure a unique local Hamiltonian of the binary.
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from response import EDGES, hist, ETA, PURE_CP
from probe import FLINAK, R

TSTAR = 783.15
DENSITY = np.array([[2.325, 0.000464], [2.696, 0.000590], [2.642, 0.000657]])
DENSITY_LIMITS = np.array([[1133.0, 1313.0], [1273.0, 1473.0], [1143.0, 1283.0]])
BASE = np.asarray(FLINAK.descriptors)
SUPPORT = np.arange(3, 11)
P = np.zeros((3, len(SUPPORT)))
for i, (n, edge) in enumerate(EDGES):
    ns, weights, _, _ = hist(n, edge)
    P[i, ns - SUPPORT[0]] = weights
MEAN = P @ SUPPORT
CENTER = SUPPORT - MEAN[:, None]
VAR = (P * CENTER**2).sum(axis=-1)
# For z proportional to number density at Tstar,
# d<z>/dlnT = u * var(z) = -alpha T <z>. Gap in K per neighbor.
GAP = -(TSTAR**2) * DENSITY[:, 1] / (DENSITY[:, 0] - DENSITY[:, 1] * TSTAR) * MEAN / VAR
NMIN = np.array([n for n, _ in EDGES], dtype=float)
NMAX = np.array([n + len(e) - 2 for n, e in EDGES], dtype=float)


def moments(field):
    """Cumulants of an exponentially tilted, finite coordination distribution."""
    ex = field[..., None] * CENTER
    top = np.max(ex, axis=-1, keepdims=True)
    v = P * np.exp(ex - top)
    total = v.sum(axis=-1, keepdims=True)
    p = v / total
    mu = (p * CENTER).sum(axis=-1)
    dx = CENTER - mu[..., None]
    return (
        MEAN + mu,
        (p * dx**2).sum(axis=-1),
        (p * dx**3).sum(axis=-1),
        np.log(total[..., 0]) + top[..., 0],
    )


@dataclass(frozen=True)
class Model:
    name: str
    path: str
    relax: bool = False
    raw: bool = False
    motif: bool = True

    def __post_init__(self):
        if self.path not in ("constant", "density", "tilt", "reverse", "Li_only", "K_only"):
            raise ValueError("Unknown physical response")
        if self.relax and self.path == "density":
            raise ValueError("There is no site Hamiltonian specified for a linear density")
        if self.count > 10:
            raise ValueError("Parameter ceiling crossed")

    @property
    def count(self):
        return FLINAK.count - (not self.motif)

    @property
    def scale(self):
        return np.ones(3) if self.raw else BASE / MEAN

    @property
    def gap(self):
        if self.path == "constant":
            return GAP * 0
        if self.path == "reverse":
            return -GAP
        if self.path == "Li_only":
            return GAP * [1, 0, 0]
        if self.path == "K_only":
            return GAP * [0, 0, 1]
        return GAP


FIXED = Model("fixed", "constant")
DENS = Model("density", "density")
TILT = Model("tilt", "tilt")
RELAX = Model("relax", "tilt", True)
RAW = Model("raw", "tilt", True, True)
STATIC = Model("static_relax", "constant", True)
REVERSE = Model("reverse", "reverse", True)
LI_ONLY = Model("Li_only", "Li_only", True)
K_ONLY = Model("K_only", "K_only", True)
MAIN = (FIXED, DENS, TILT, RELAX)
CASES = (*MAIN, STATIC, RAW, REVERSE, LI_ONLY, K_ONLY)


@lru_cache(maxsize=512)
def reference(t, model):
    """Return mean and two logarithmic derivatives, plus natural field and fluctuation data."""
    if not np.isfinite(t) or t <= 0:
        raise ValueError("Temperature must be positive in K")
    if model.path == "density":
        a, b = DENSITY.T
        z = MEAN * (a - b * t) / (a - b * TSTAR)
        dz = -MEAN * b * t / (a - b * TSTAR)
        if np.min(z) <= 0:
            raise ArithmeticError("Nonphysical density")
        return z, dz, dz, None, None, None
    e = model.gap
    factor = e / t
    theta = e * (1 / TSTAR - 1 / t)
    z, v, k, logp = moments(theta)
    return z, factor * v, factor * factor * k - factor * v, theta, v, logp


def weights(z, model):
    w = (z * model.scale) ** ETA
    return w, ETA * w / z, ETA * (ETA - 1) * w / z**2


def trends(t, model):
    z, d, dd, *_ = reference(t, model)
    w, p, q = weights(z, model)
    return w, p * d, q * d * d + p * dd


def parameters():
    from intervals import save

    rows = []
    for i, salt in enumerate(FLINAK.labels):
        rows.append(
            [
                salt,
                MEAN[i],
                VAR[i],
                GAP[i],
                R * GAP[i],
                R * VAR[i] * (GAP[i] / TSTAR) ** 2,
                PURE_CP[i],
                *DENSITY[i],
                *DENSITY_LIMITS[i],
            ]
        )
    save(
        "external",
        "salt mean variance gap_K gap_J_mol heat_site pure_Cp density_a density_b T_low T_high",
        rows,
    )
    rows = []
    for model in CASES:
        for t in (732.9, 783.15, 818.15, 963.15, 1121.0, 1176.0, 1360.0):
            z, _, _, _, v, _ = reference(t, model)
            w, d, dd = trends(t, model)
            b = (w[2] - w[0]) / (w[0] + w[2])
            slope = 0.5 * (d[2] / w[2] - d[0] / w[0])
            cp = R * v * (model.gap / t) ** 2 if v is not None else [np.nan] * 3
            rows.append([model.name, t, *z, *w, b, slope, *cp])
    save("thermal_weights", "model T zLi zNa zK wLi wNa wK a_LiK atanh_slope CpLi CpNa CpK", rows)


if __name__ == "__main__":
    parameters()

"""Anisotropic Gaussian, site-volume and pair-entropy hypotheses.
All q add T*q to G. No heat terms are implicit here.
"""

from dataclasses import dataclass
from functools import lru_cache
from math import comb
import numpy as np
from base28 import R, save
from binary import Edge
from lattice import BORN, ELEC, VOL, EPS, spectrum
from imbalance import correction
from cages import factors
import heavy_transfer as ht
import transfer_laws as tr

MASS = np.array([6.941, 22.989769, 39.0983, 85.4678, 132.90545])
REDUCED = 1 / (1 / MASS + 1 / 18.998403)
OMEGA2 = np.array([(w @ z**2) / 6 for z, w in map(spectrum, range(5))])
LOG2 = np.array([np.exp(w @ np.log(z) / 3) for z, w in map(spectrum, range(5))])
DESCRIPTORS = {
    "pim": ht.ALPHA + 7.9,
    "alpha": ELEC,
    "screen": ELEC / BORN,
    "optical": BORN**2 / (EPS * VOL[:5]),
    "volume": VOL[:5],
    "sphere": ht.RAD**3,
    "rms": REDUCED * OMEGA2,
    "geo": np.sqrt(MASS) * LOG2,
    "strain": REDUCED * OMEGA2 * VOL[:5] ** (2 / 3),
}
SHELL, PROB = factors(783.15, "frozen")
PROB = np.ravel(PROB[0])
assert np.isclose(PROB.sum(), 1)
CHANNELS = {
    "single": (1, 0),
    "trans": (2, 0),
    "vector": (3, 0),
    "axial": (2, 1),
    "chain": (1, 2),
    "opposed": (1, 1),
    "reverse": (0, 2),
    "series": (0, 3),
}


def gap(x, k):
    """Dimensionless log AM/GM, log1p keeps the small-contrast limit."""
    return np.log1p((1 - x) * (k - 1)) - (1 - x) * np.log(k)


@lru_cache(None)
def bernstein(k, n):
    f = np.arange(n + 1) / n
    return np.array([comb(n, i) for i in range(n + 1)]) * gap(f, k)


def finite(x, k, n):
    if n == 0:
        return gap(x, k)
    if n == -1:
        return sum(p * finite(x, k, int(s)) for p, s in zip(PROB, SHELL, strict=True))
    if n < 2:
        raise ValueError(n)
    i = np.arange(n + 1)
    return np.sum(
        bernstein(k, n) * x[..., None] ** i * (1 - x[..., None]) ** (n - i), axis=-1
    )


def site_weights(x, i, j, sampling):
    if sampling == "mole":
        return x, 1.0
    w = {"stub": ht.W, "site": ht.Z, "space": VOL}[sampling]
    v = w[i] * x + w[j] * (1 - x)
    return x * w[i] / v, 2 * v / (w[i] + w[j])


@dataclass(frozen=True)
class Mechanism:
    name: str
    channel: str
    n: int = 0
    sampling: str = "mole"
    invert: bool = False

    @property
    def title(self):
        return f"{self.name}_{self.channel}_{self.n}_{self.sampling}" + (
            "_inv" if self.invert else ""
        )

    def value(self, i, j, x):
        x = np.asarray(x, float)
        a, b = CHANNELS[self.channel]
        data = DESCRIPTORS[self.name]
        k = data[j] / data[i]
        if self.invert:
            k = 1 / k
        p, s = site_weights(x, i, j, self.sampling)
        v = a * finite(p, k, self.n) if a else 0.0
        if b:
            v = v - b * finite(p, 1 / k, self.n)
        return s * 0.5 * R * v


def paired(j, key, m, rule="use_old", ref="SP", middle="carry"):
    def excess(x):
        fun = tr.surface(j, x, key)
        u = m.value(0, j, x)
        if rule == "use_old" and j == 3:
            u = correction(j, key, x, "supply_local")
        elif rule == "absolute":
            u = u - tr.refs(j, x)[1]
        elif rule == "residual":
            u = u + correction(j, key, x, "supply_local")
        elif rule not in ("add", "use_old"):
            raise ValueError(rule)

        def at(t):
            g, h, c = fun(t)
            return g + t * u, h, c

        return at

    return Edge(j, key + "_" + rule + "_" + m.title, excess, ref, middle)


def table():
    rows = []
    for name, z in DESCRIPTORS.items():
        for i, r in enumerate(z):
            rows.append([name, i, r, r / z[0], gap(0.5, r / z[0]) * R])
    save("descriptors", "source index value ratio trans_cost", rows)


if __name__ == "__main__":
    table()

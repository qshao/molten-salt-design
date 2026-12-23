"""Five binary liquids using only the Python standard library. Mole fractions are neutral salts."""

import argparse
import csv
from dataclasses import dataclass
from functools import lru_cache
import json
from math import exp, erf, log, pi, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "constants.json").read_text())
R = DATA["R"]
LIQUIDS = DATA["liquids"]


@dataclass(frozen=True)
class Jet:
    """Value and actual first and second composition derivatives."""

    v: float
    d: float = 0.0
    h: float = 0.0

    def __add__(self, other):
        a = asjet(other)
        return Jet(self.v + a.v, self.d + a.d, self.h + a.h)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.d, -self.h)

    def __sub__(self, other):
        return self + -asjet(other)

    def __rsub__(self, other):
        return other + -self

    def __mul__(self, other):
        a = asjet(other)
        return Jet(
            self.v * a.v,
            self.d * a.v + self.v * a.d,
            self.h * a.v + 2 * self.d * a.d + self.v * a.h,
        )

    __rmul__ = __mul__

    def apply(self, u, d, h):
        return Jet(u, d * self.d, h * self.d * self.d + d * self.h)

    def __pow__(self, n):
        if n == 0:
            return Jet(1.0)
        if n == 1:
            return self
        v = self.v
        return self.apply(v**n, n * v ** (n - 1), n * (n - 1) * v ** (n - 2))

    def __truediv__(self, other):
        return self * asjet(other) ** -1

    def __rtruediv__(self, other):
        return other * self**-1

    def log(self):
        return self.apply(log(self.v), 1 / self.v, -1 / self.v**2)

    def erf(self):
        d = 2 / sqrt(pi) * exp(-(self.v**2))
        return self.apply(erf(self.v), d, -2 * self.v * d)


def asjet(x):
    return x if isinstance(x, Jet) else Jet(float(x))


def poly(a, x):
    value = Jet(0.0)
    for u in reversed(a):
        value = value * x + u
    return value


def energetic_terms(p, x):
    c = p["x_e"]
    z = x * (1 - x)
    h = poly(p["H"], x) + p["strain"] * z * (x - c) ** 2
    s = poly(p["S"], x)
    if "exchange" in p:
        w = p["width"]
        s -= R * p["exchange"] * z * w * sqrt(pi / 2) * ((x - c) / (sqrt(2) * w)).erf()
    return h, s


@lru_cache(None)
def parameters(key):
    p = LIQUIDS[key]
    c = p["x_e"]
    z = c * (1 - c)
    h, s = energetic_terms(p, Jet(c, 1.0))
    g = 1 + z * (h.h / p["T_e"] - s.h) / R
    a, b = p["coordination"]
    degree = c * a + (1 - c) * b
    if key == "LK-Cl":
        degree = round(degree)
    N = 1 + degree * (1 + (degree - 1) + (degree - 1) ** 2)
    return g, N


def angular(v):
    # Integral from 0 to 1 of exp(−v²u²) du. Avoid cancellation at v=0.
    if abs(v.v) > 0.15:
        return sqrt(pi) / 2 * v.erf() / v
    s = -(v * v)
    q = Jet(1.0)
    out = q
    for j in range(1, 11):
        q = q * s / j
        out += q / (2 * j + 1)
    return out


def correction(key, x):
    p = LIQUIDS[key]
    c = p["x_e"]
    z = x * (1 - x)
    q = c * (1 - c)
    if key == "NC-F":
        # Eq. 11. Two transverse displacements and the volume around dilute Cs.
        _, n = parameters(key)
        chi = n * (x - c) ** 2 / q
        a, b = p["distance_angstrom"]
        j = round(p["coordination"][1] * (p["coordination"][1] - 1)) - 1
        volume = z * (x**j - c**j - j * c ** (j - 1) * (x - c))
        return z / (n * q) * ((1 + 2 * chi) / (1 + chi)).log() - 3 * log(b / a) * volume
    if key == "LK-Cl":
        g, N = parameters(key)
        v = (x - c) ** 2 * (N * g / q)
        return -(g - 1) * z / (4 * N * g * q) * (1 - (1 + v) ** -2)
    if key == "NR-F":
        g, N = parameters(key)
        G = p["factor_ceiling"]
        d, e = p["distance_angstrom"]
        beta = (d**3 - e**3) / (c * d**3 + (1 - c) * e**3)
        v = sqrt(N * G / (2 * q)) * (x - c) / (1 + beta * (x - c))
        return -(1 - g / G) * z / (q * N) * angular(v).log()
    return Jet(0.0)


def fusion(salt, t):
    a, b, c, e, f = DATA["fusion"][salt]
    return a + t * (b + c * t + e * log(t)) + f / t


def terms(key, x):
    p = LIQUIDS[key]
    v = Jet(x, 1.0)
    h, s = energetic_terms(p, v)
    return h, s - R * correction(key, v)


def state(key, x, t):
    """Homogeneous liquid, possibly metastable. Returns per mole of neutral salt."""
    p = LIQUIDS[key]
    if not 0 < x < 1:
        raise ValueError("Use a strictly interior composition for chemical potentials.")
    if not p["T_min"] <= t <= 1300:
        raise ValueError("Temperature outside audit range.")
    h, s = terms(key, x)
    g = h - t * s
    mu = [g.v + (1 - j - x) * g.d + R * t * log(y) for j, y in enumerate([x, 1 - x])]
    drive = [fusion(salt, t) + a for salt, a in zip(p["salts"], mu)]
    return dict(
        system=key,
        salts=p["salts"],
        x=x,
        T_K=t,
        H_mix_J_mol=h.v,
        S_ex_J_mol_K=s.v,
        G_mix_J_mol=x * mu[0] + (1 - x) * mu[1],
        Gamma=1 + x * (1 - x) * g.h / (R * t),
        activity=[exp(u / (R * t)) for u in mu],
        liquid_minus_solid_J_mol=drive,
    )


def liquidus(key, x):
    p = LIQUIDS[key]
    if not 0 <= x <= 1:
        raise ValueError("Composition must be in [0,1].")
    if x == p["x_e"]:
        return p["T_e"]
    i = int(x < p["x_e"])
    h, s = terms(key, x)
    salt = p["salts"][i]
    H = h.v + (1 - x - i) * h.d
    S = s.v + (1 - x - i) * s.d - R * log(1 - x if i else x)

    def f(t):
        return fusion(salt, t) + H - t * S

    low, high = p["T_e"], 1300.0
    if f(low) < -1.0e-7 or f(high) > 1.0e-7:
        raise ArithmeticError("Missing root bracket.")
    for _ in range(50):
        mid = 0.5 * (low + high)
        if f(mid) > 0:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def reproduce(panel="all"):
    excluded = {"all": "SP_ref49", "alternative": "Deadmore"}[panel]
    for file in ("observations.csv", "samuseva.csv"):
        with (HERE / file).open() as source:
            for row in csv.DictReader(source):
                if row["source"] == excluded:
                    continue
                t = liquidus(row["system"], float(row["x"]))
                yield dict(**row, prediction=t, error=t - float(row["observed"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key", nargs="?", choices=list(LIQUIDS))
    parser.add_argument("x", type=float, nargs="?")
    parser.add_argument("--temperature", type=float)
    parser.add_argument(
        "--panel",
        choices=["all", "alternative"],
        default="all",
        help="Use Lipkina or SP transcription of Deadmore and Machin.",
    )
    args = parser.parse_args()
    if args.key is None and args.x is None and args.temperature is None:
        data = list(reproduce(args.panel))
        assert len(data) == 104 and len({r["id"] for r in data}) == 104
        for k in [*LIQUIDS, "all"]:
            errors = [abs(r["error"]) for r in data if k == "all" or k == r["system"]]
            n = len(errors)
            print(
                f"{k:6s}  RMS {sqrt(sum(e * e for e in errors) / n):.4f} K   maximum {max(errors):.4f} K   below 10 K {sum(e < 10 for e in errors)}/{n}"
            )
        return
    if args.key is None or args.x is None:
        parser.error("Supply both a mixture and a mole fraction.")
    if not 0 <= args.x <= 1:
        parser.error("Specify a mole fraction between 0 and 1.")
    t = liquidus(args.key, args.x)
    info = dict(system=args.key, x=args.x, liquidus_K=t)
    if args.temperature is not None and not 0 < args.x < 1:
        parser.error("Specify an interior composition to request a liquid state.")
    if (
        args.temperature is not None
        and not LIQUIDS[args.key]["T_min"] <= args.temperature <= 1300
    ):
        parser.error("Temperature outside audit range.")
    if 0 < args.x < 1:
        T = t if args.temperature is None else args.temperature
        info.update(state(args.key, args.x, T))
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()

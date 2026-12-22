"""Five binary liquids using only the Python standard library. Mole fractions are neutral salts."""

import argparse
import csv
from dataclasses import dataclass
from functools import lru_cache
import json
from math import comb, exp, erf, log, pi, sqrt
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


def reference(p, x):
    c = p["x_e"]
    z = x * (1 - x)
    h = poly(p["H"], x) + p["strain"] * z * (x - c) ** 2
    s = poly(p["S"], x)
    if "exchange" in p:
        w = p["width"]
        s -= R * p["exchange"] * z * w * sqrt(pi / 2) * ((x - c) / (sqrt(2) * w)).erf()
    return h, s


def balanced(x, ratio):
    y = x * ratio / (1 - x + x * ratio)
    return sum(comb(147, j) * y**j * (1 - y) ** (147 - j) for j in range(72, 76))


def raw(p, x, modes=3):
    a, b = p["coordination"]
    qa, qb = round(a * (a - 1)), round(b * (b - 1))
    K, L = p["shell_stiffness"]
    amp = 0.5 * log((K + L) / (2 * sqrt(K * L)))
    d, e = p["distance_angstrom"]
    return amp * (balanced(x, e / d) - modes * balanced(x, d / e)) + 3 * log(e / d) * (
        (1 - x) * x**qa - x * (1 - x) ** qb
    )


@lru_cache(None)
def parameters(key, modes=3):
    p = LIQUIDS[key]
    c = p["x_e"]
    z = c * (1 - c)
    h, s = reference(p, Jet(c, 1.0))
    g = 1 + z * (h.h / p["T_e"] - s.h) / R
    if key == "NC-F":
        f = raw(p, Jet(c, 1.0), modes)
        A = f.v / z
        return A, (f.d - A * (1 - 2 * c)) / z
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


def correction(key, x, modes=3):
    p = LIQUIDS[key]
    c = p["x_e"]
    z = x * (1 - x)
    q = c * (1 - c)
    if key == "NC-F":
        a, b = parameters(key, modes)
        return raw(p, x, modes) - z * (a + b * (x - c))
    if key == "LK-Cl":
        g, N = parameters(key, modes)
        v = (x - c) ** 2 * (N * g / q)
        return -(g - 1) * z / (4 * N * g * q) * (1 - (1 + v) ** -2)
    if key == "NR-F":
        g, N = parameters(key, modes)
        G = p["factor_ceiling"]
        d, e = p["distance_angstrom"]
        beta = (d**3 - e**3) / (c * d**3 + (1 - c) * e**3)
        v = sqrt(N * G / (2 * q)) * (x - c) / (1 + beta * (x - c))
        return -(1 - g / G) * z / (q * N) * angular(v).log()
    return Jet(0.0)


def fusion(salt, t):
    a, b, c, e, f = DATA["fusion"][salt]
    return a + t * (b + c * t + e * log(t)) + f / t


def terms(key, x, modes=3):
    if modes not in (2, 3):
        raise ValueError("modes must be 2 or 3")
    p = LIQUIDS[key]
    v = Jet(x, 1.0)
    h, s = reference(p, v)
    return h, s - R * correction(key, v, modes)


def state(key, x, t, modes=3):
    """Homogeneous liquid, possibly metastable. Returns per mole of neutral salt."""
    p = LIQUIDS[key]
    if not 0 < x < 1:
        raise ValueError("Use a strictly interior composition for chemical potentials.")
    if not p["T_min"] <= t <= 1300:
        raise ValueError("Temperature outside audit range.")
    h, s = terms(key, x, modes)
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


def liquidus(key, x, modes=3):
    p = LIQUIDS[key]
    if not 0 <= x <= 1:
        raise ValueError("Composition must be in [0,1].")
    if x == p["x_e"]:
        return p["T_e"]
    i = int(x < p["x_e"])
    h, s = terms(key, x, modes)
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


def reproduce(modes=3):
    with (HERE / "observations.csv").open() as source:
        for r in csv.DictReader(source):
            t = liquidus(r["system"], float(r["x"]), modes)
            yield dict(**r, prediction=t, error=t - float(r["observed"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key", nargs="?", choices=list(LIQUIDS))
    parser.add_argument("x", type=float, nargs="?")
    parser.add_argument("--temperature", type=float)
    parser.add_argument(
        "--modes",
        type=int,
        choices=[2, 3],
        default=3,
        help="NaF–CsF released directions (3 frozen or 2 transverse)",
    )
    parser.add_argument("--panel", choices=["primary","alternative","archive"],default="primary",
                        help="Use one historical NaF–CsF transcription or all 101 archived entries.")
    args = parser.parse_args()
    if args.key is None and args.x is None and args.temperature is None:
        excluded = {"primary":"SP_ref49", "alternative":"Deadmore","archive":None}[args.panel]
        data = [r for r in reproduce(args.modes) if r["source"] != excluded]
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
    t = liquidus(args.key, args.x, args.modes)
    info = dict(system=args.key, x=args.x, liquidus_K=t)
    if args.key == "NC-F":
        info["released_directions"] = args.modes
    if args.temperature is not None and not 0 < args.x < 1:
        parser.error("Specify an interior composition to request a liquid state.")
    if (
        args.temperature is not None
        and not LIQUIDS[args.key]["T_min"] <= args.temperature <= 1300
    ):
        parser.error("Temperature outside audit range.")
    if 0 < args.x < 1:
        T = t if args.temperature is None else args.temperature
        info.update(state(args.key, args.x, T, args.modes))
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()

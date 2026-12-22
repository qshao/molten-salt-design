"""Local sensitivity of NaF saturation to the assumed count budget, Eq. 10."""

from pathlib import Path
import json
import csv
from math import erf, exp, sqrt, pi, log
from scipy.optimize import brentq
from numpy.polynomial import Polynomial as P

root = Path(__file__).resolve().parent
paper = root
config = json.loads((paper / "calculator/constants.json").read_text())
p = config["liquids"]["NR-F"]
R, c, te = config["R"], p["x_e"], p["T_e"]
x = P([0, 1])
Z = x * (1 - x)
H = P(p["H"]) + p["strain"] * Z * (x - c) ** 2
S = P(p["S"])
a, b, d, e, g = config["fusion"]["NaF"]


def L(y, T):
    return (
        -(
            a
            + b * T
            + d * T * T
            + e * T * log(T)
            + g / T
            + H(y)
            + (1 - y) * H.deriv()(y)
        )
        / (R * T)
        + (S(y) + (1 - y) * S.deriv()(y)) / R
        - log(y)
    )


gamma = 1 + Z(c) * (H.deriv(2)(c) / te - S.deriv(2)(c)) / R
da, db = p["distance_angstrom"]
beta = (da**3 - db**3) / (c * da**3 + (1 - c) * db**3)
za, zb = p["coordination"]
z = c * za + (1 - c) * zb
N = 1 + z * (1 + (z - 1) + (z - 1) ** 2)


def q(y, G):
    s = N * G / Z(c) * ((y - c) / (1 + beta * (y - c))) ** 2
    A = sqrt(pi / (2 * s)) * erf(sqrt(s / 2))
    dl = (1 - exp(-s / 2) / A) / ((y - c) * (1 + beta * (y - c)))
    return (1 - gamma / G) * (1 - y) ** 2 * (-log(A) + y * dl) / (N * Z(c))


with (paper / "inputs/pair_certificates.csv").open() as f:
    low = next(
        float(r["gamma"]) for r in csv.DictReader(f) if r["name"] == "NR-F_6_zero_count"
    )
rows = []
high = p["factor_ceiling"]
with (paper / "results/primary_states.csv").open() as f:
    for r in csv.DictReader(f):
        if r["id"] not in ("O5", "O6"):
            continue
        y, t = float(r["x"]), float(r["observed"])

        def error(G):
            return brentq(lambda T: L(y, T) - q(y, G), te, 1300) - t

        boundary = brentq(lambda G: error(G) + 10, low, high)
        assert abs(error(high) - (float(r["T"]) - t)) < 1e-7
        rows.append(
            dict(
                id=r["id"],
                G_low=low,
                G_high=high,
                G_at_minus10=boundary,
                error_low=error(low),
                error_high=error(high),
            )
        )
        print(
            r["id"],
            "G at -10 K, low G error, original G error",
            boundary,
            error(low),
            error(high),
        )

with (root / "results/angular.csv").open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)

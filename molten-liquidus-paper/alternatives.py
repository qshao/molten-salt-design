"""NaF–CsF at common composition. Vary reference, temperature scale or symbol centers."""

from pathlib import Path
import csv
import json
import numpy as np
from numpy.polynomial import Polynomial as P
from scipy.integrate import quad
from scipy.optimize import brentq

root = Path(__file__).resolve().parent
paper = root
config = json.loads((paper / "calculator/constants.json").read_text())
with (paper / "results/primary_states.csv").open() as f:
    data = {
        r["id"]: (float(r["x"]), float(r["observed"]))
        for r in csv.DictReader(f)
        if r["system"] == "NC-F"
    }
p = config["liquids"]["NC-F"]
R, c, te = config["R"], p["x_e"], p["T_e"]
original = data.copy()
for i in ["57", "69"]:
    data[i] = (0.4, data[i][1])
x = P([0, 1])
Z = x * (1 - x)
A = Z * (x - c) ** 2
H = P(p["H"]) + p["strain"] * A


summary = []


def check(name, data, F, xs, qs, tol=24, turns=1):
    nonzero = np.diff(qs)
    assert np.count_nonzero(np.diff(np.sign(nonzero[nonzero != 0]))) == turns

    def q(y):
        if y <= c or y >= 1:
            return 0.0
        i = np.searchsorted(xs, y) - 1
        u = np.log(y / xs[i]) / np.log(xs[i + 1] / xs[i])
        return qs[i] * (1 - u) ** 2 * (1 + 2 * u) + qs[i + 1] * u * u * (3 - 2 * u)

    def residual(y):
        if y <= c:
            return 0.0
        return (1 - y) * quad(
            lambda z: q(z) / (1 - z) ** 2,
            c,
            y,
            points=xs[(xs > c) & (xs < y)],
            epsabs=1e-12,
        )[0]

    def minimum(poly, lo=0, hi=1):
        v = [lo, hi] + [
            r.real
            for r in poly.deriv().roots()
            if abs(r.imag) < 1e-8 and lo < r.real < hi
        ]
        return min(poly(t) for t in v)

    gamma = 1.0
    for T in [600, 1300]:
        ref = 1 + Z * (H.deriv(2) / (R * T) + F.deriv(2))
        for lo, hi, s in zip(
            [0, *xs[:-1]], xs, [0, *np.diff(qs) / np.diff(np.log(xs))]
        ):
            gamma = min(gamma, minimum(ref, lo, hi) + min(0, 1.5 * s))
    assert gamma > 0.37
    min_heat = float("inf")
    print(
        "Gamma lower bound",
        gamma,
        "max molar entropy change of reference",
        -R * minimum(-F),
    )
    for j, salt in enumerate(p["salts"]):
        a, b, d, e, g = config["fusion"][salt]
        assert max(-2 * d + 4 * g / t**3 for t in [600, 1300]) < 0
        heat = min(a - d * t * t - e * t + 2 * g / t for t in [600, 1300]) + minimum(
            H + (1 - j - x) * H.deriv()
        )
        assert heat > 16640
        min_heat = min(min_heat, heat)
        print(salt, "heat lower bound", heat)

    def driving(y, T, j):
        a, b, d, e, g = config["fusion"][p["salts"][j]]
        fus = a + b * T + d * T**2 + e * T * np.log(T) + g / T
        value = residual(y)
        change = q(y) if j == 0 else (value - y * q(y)) / (1 - y)
        return (
            (fus + H(y) + (1 - j - y) * H.deriv()(y)) / (R * T)
            + np.log([y, 1 - y][j])
            + F(y)
            + (1 - j - y) * F.deriv()(y)
            + change
        )

    assert all(abs(driving(c, te, i)) < 1.0e-9 for i in [0, 1])
    records = []
    for ident, (y, t) in data.items():
        i = int(y < c)
        T = brentq(lambda temp: driving(y, temp, i), te, 1300)
        other = driving(y, T, 1 - i)
        assert other < 0 and abs(T - t) < tol + 1e-8
        records.append(
            dict(
                id=ident,
                x=y,
                original_x=original[ident][0],
                original_temperature=original[ident][1],
                scenario_temperature=t,
                T=T,
                error=T - t,
                other_D_over_RT=other,
                residual_q_A=q(y),
                total_q_A=q(y) + F(y) + (1 - y) * F.deriv()(y),
            )
        )
        if name == "reference" and ident == "68":
            upper = q(y) - driving(y, t + 24, 0)
            print("Residual upper limit at 68", upper)
            assert upper < -0.0362
    print("Largest absolute deviation", max(abs(r["error"]) for r in records))
    assert len(records) == 22
    summary.append(
        dict(
            case=name,
            n=len(records),
            tol=tol,
            turns=turns,
            M=sum(abs(np.diff(qs))) / 2,
            gamma_bound=gamma,
            min_heat=min_heat,
            max_ref_entropy_change=-R * minimum(-F),
            max_other=max(r["other_D_over_RT"] for r in records),
            rms=np.mean([r["error"] ** 2 for r in records]) ** 0.5,
            worst=max(abs(r["error"]) for r in records),
        )
    )
    print("RMS", np.mean([r["error"] ** 2 for r in records]) ** 0.5)
    with (root / "results" / (name + ".csv")).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=records[0])
        writer.writeheader()
        writer.writerows(records)


xs = np.array([c, 0.4, *[data[i][0] for i in ["68", "55", "66", "64"]], 1.0])
qs = np.array([0, -0.0002, -0.0363, -0.0073, -0.0072, -0.0015, 0])
check("reference", data, 0.25 * A, xs, qs)
with (paper / "results/primary_states.csv").open() as f:
    shifts = {
        r["id"]: (-5 if r["source"] == "Lipkina" else 5)
        for r in csv.DictReader(f)
        if r["id"] in data
    }
shifted = {i: (y, t + shifts[i]) for i, (y, t) in data.items()}
y, t = shifted["64"]
T = t - 24
a, b, d, e, g = config["fusion"]["NaF"]
L = -(
    a + b * T + d * T * T + e * T * np.log(T) + g / T + H(y) + (1 - y) * H.deriv()(y)
) / (R * T) - np.log(y)
print("At ID 64, q lower bound", L)
assert L > 0
check(
    "shifted",
    shifted,
    0 * A,
    np.array([c, data["66"][0], y, 1.0]),
    np.array([0.0, 0.0, L, 0.0]),
)

# The original graph calibration is fixed. Only refit the vertical centers of 57 and 69.
recentered = data.copy()
for ident, py in [("57", 704.96403648), ("69", 826.21466058)]:
    recentered[ident] = (0.4, 1300 - (py - 19.5) * 500 / 1302)
print("Refit pair half separation", (recentered["57"][1] - recentered["69"][1]) / 2)


def limiting_q(ident, sign):
    y, t = recentered[ident]
    T = t + sign * 23.48
    return -(
        a
        + b * T
        + d * T * T
        + e * T * np.log(T)
        + g / T
        + H(y)
        + (1 - y) * H.deriv()(y)
    ) / (R * T) - np.log(y)


ids = ["57", "68", "55", "66", "64"]
v = np.array([0, *[limiting_q(j, i) for j, i in zip(ids, [-1, 1, -1, 1, -1])], 0])
print("New entropy variation", R * sum(abs(np.diff(v))))
check("recentered", recentered, 0 * A, xs, v, tol=23.48, turns=3)

with (root / "results/alternatives.csv").open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=summary[0])
    writer.writeheader()
    writer.writerows(summary)

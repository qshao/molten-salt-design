"""Bounds for NaF partial molar entropy and enthalpy on the NaF liquidus."""

import csv
import json
import math
from pathlib import Path

root = Path(__file__).resolve().parent
paper = root
config = json.loads((paper / "calculator/constants.json").read_text())
R = config["R"]
p = config["liquids"]["NC-F"]
c, Te = p["x_e"], p["T_e"]
with (paper / "results/primary_states.csv").open() as f:
    rows = {i["id"]: i for i in csv.DictReader(f)}
assert len(rows) == 91 and not any(r["source"] == "SP_ref49" for r in rows.values())


def limit(x, T):
    """Equation 6 evaluated directly for NaF in NaF-CsF."""
    a, b, d, e, g = config["fusion"]["NaF"]
    fusion = a + b * T + d * T * T + e * T * math.log(T) + g / T
    h = sum(v * x**j for j, v in enumerate(p["H"]))
    hx = sum(j * v * x ** (j - 1) for j, v in enumerate(p["H"]) if j)
    z = x * (1 - x)
    h += p["strain"] * z * (x - c) ** 2
    hx += p["strain"] * ((1 - 2 * x) * (x - c) ** 2 + 2 * z * (x - c))
    assert p["S"] == [0]
    return -math.log(x) - (fusion + h + (1 - x) * hx) / (R * T)


def rms(e):
    return (sum(v * v for v in e) / len(e)) ** 0.5


for law in ["SP", "strain", "T"]:
    errors = {i: float(r[law]) - float(r["observed"]) for i, r in rows.items()}
    print(
        law,
        "RMS, max, worst ID, count below 10 K",
        rms(errors.values()),
        max(map(abs, errors.values())),
        max(errors, key=lambda i: abs(errors[i])),
        sum(abs(e) < 10 for e in errors.values()),
    )
    if law == "T":
        assert round(rms(errors.values()), 2) == 9.13
        assert sum(abs(e) < 10 for e in errors.values()) == 76

with (paper / "results/sensitivity.csv").open() as f:
    witnesses = [
        row
        for row in csv.DictReader(f)
        if row["correction"] == "enthalpy" and int(row["n"]) == 22
    ]


def evaluate(tol, common):
    pts = {}
    for i, r in rows.items():
        if r["system"] != "NC-F":
            continue
        x = 0.4 if common and i in ("57", "69") else float(r["x"])
        if x <= c:
            continue
        lo, hi = (float(r["observed"]) + sign * tol for sign in [-1, 1])
        pts[i] = (lo, hi, limit(x, lo), limit(x, hi))
    times = [pts["57"][0], pts["68"][1], pts["55"][0]]
    a, b, d = pts["57"][2], pts["68"][3], pts["55"][2]
    margins = [a, a - b, d - b, d]
    assert min(margins) > 0

    def sufficient(weights, base):
        left = [base] + weights
        right = weights + [0]
        return min(m / (l + r) for m, l, r in zip(margins, left, right))

    out = {
        "kelvin": tol,
        "common_x": common,
        "a57": a,
        "b68": b,
        "a55": d,
        "entropy_variation": 2 * R * (a - b + d),
    }
    # E bounds the absolute partial enthalpy correction on each temperature path.
    B = [(1 / Te - 1 / t) / R for t in times]
    out["activity_sufficient"] = sufficient(B, 0)
    for case, weights in [
        ("general", [b + 1 / (R * Te) for b in B]),
        ("constant_H", [1 / (R * t) for t in times]),
    ]:
        out[case + "_sufficient"] = sufficient(weights, 1 / (R * Te))
        out[case + "_zero_at_eutectic"] = sufficient(weights, 0.0)
    # If delta S vanishes throughout, delta h is independent of T at fixed x.
    # Saturation between lo and hi requires RTlo L(lo) <= delta h <= RThi L(hi).
    required = {i: max(0, R * lo * L, -R * hi * U) for i, (lo, hi, L, U) in pts.items()}
    out["controlling_id"] = max(required, key=required.get)
    out["enthalpy_lower_bound"] = max(required.values())
    for w in witnesses:
        if (float(w["tolerance"]), w["common"] == "True") == (tol, common):
            assert math.isclose(
                float(w["max_abs_dh_A"]), max(required.values()), abs_tol=1e-7
            )
            assert float(w["lower_Gamma"]) > 0 and float(w["heat_lower_bound"]) > 0
            out["witness_max_abs_dh_A"] = float(w["max_abs_dh_A"])
    return out


cases = [evaluate(23.48, False), evaluate(24, False)] + [
    evaluate(t, True) for t in [24, 25, 26, 27]
]
with (root / "results/caloric_limits.csv").open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=cases[0])
    writer.writeheader()
    writer.writerows(cases)
assert cases[0]["controlling_id"] == cases[2]["controlling_id"] == "55"
assert round(cases[0]["activity_sufficient"], 1) == 589.6
assert round(cases[2]["entropy_variation"], 4) == 0.7275
assert sum("witness_max_abs_dh_A" in q for q in cases) == 2
print("Verified the two lower bounds against the reported enthalpy-only constructions.")

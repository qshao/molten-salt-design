"""Sensitivity of the two adjacent mean thermodynamic factors to assumed temperature intervals."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import brentq

paper = Path(__file__).resolve().parent
sys.path.insert(0, str(paper))
from bounds import window
from calculator.historical import LIQUIDS, R, Jet, poly

measurements = pd.read_csv(
    paper / "results/paper_temperatures.csv", dtype={"id": str}
).set_index("id")
p = LIQUIDS["NR-F"]
c, Te = p["x_e"], p["T_e"]


def loga(x):
    h, s = [poly(p[k], Jet(x, 1)) for k in ("H", "S")]
    return np.log(x) + ((h.v + (1 - x) * h.d) / Te - s.v - (1 - x) * s.d) / R


def extrema(width):
    a, b = measurements.loc["O6"], measurements.loc["446"]
    q1 = window("NR-F", 0, a.x, a.observed - width, False)
    q2 = window("NR-F", 0, b.x, b.observed + width, False)
    first = (loga(a.x) - loga(c) + q1) / np.log(a.x / c)
    second = (loga(b.x) - loga(a.x) + q2 - q1) / np.log(b.x / a.x)
    return first, second


print("NaF-RbF at the SP eutectic, fixed SP enthalpy, O6 and 446")
print("half-width (K), first lower bound, second upper bound")
for w in (5, 10, 15, 20, 30):
    print(w, *[round(v, 6) for v in extrema(w)])
print(
    "Half-width (K) at which these two bounds meet",
    brentq(lambda w: np.subtract(*extrema(w)), 5.0, 30.0),
)
for k in ["NR-F", "NC-F"]:
    g = measurements.query('system==@k and solid=="NaF"')
    for width in (0, 2, 5, 10, 15, 20, 30):
        change = g.apply(
            lambda r: 100 * np.expm1(window(k, 0, r.x, r.observed - width, False)),
            axis=1,
        )
        print(
            k,
            width,
            change.idxmax(),
            round(g.at[change.idxmax(), "x"], 5),
            round(change.max(), 3),
        )

from stability import capacity
from bounds import minimum
from scipy.optimize import linprog

# Check whether all other retained temperatures and the stability inequalities
# sharpen this two-interval comparison at the sampled widths.
integral, _, _ = capacity("NR-F", 0, False)


def gap(width):
    _, rows = minimum(
        "NR-F",
        0,
        measurements[measurements.system == "NR-F"].reset_index(),
        width,
        False,
    )
    v = pd.DataFrame(rows)
    assert v.id.iloc[1:3].tolist() == ["O6", "446"]
    x = v.y.values
    K = np.array([integral(c, z) for z in x])
    delta = np.log(x[1:3] / x[:2])
    grad = np.zeros(len(x))
    grad[0] = -1 / delta[0]
    grad[1] = 1 / delta[0] + 1 / delta[1]
    grad[2] = -1 / delta[1]
    fit = linprog(
        grad,
        A_ub=-np.diff(np.eye(len(x)), axis=0),
        b_ub=np.diff(K) - 1e-6,
        bounds=list(zip(v.lo, v.hi)),
        method="highs",
    )
    assert fit.success and (np.diff(fit.x) + np.diff(K) > 0).all()
    assert (
        abs(
            np.subtract(*extrema(width))
            - (grad @ np.array([loga(z) for z in x]) + fit.fun)
        )
        < 1e-7
    )
    return grad @ np.array([loga(z) for z in x]) + fit.fun


for w in [5, 10, 15, 20, 25, 30]:
    print("minimum gap including other NaF observations", w, gap(w))


def contrast(width):
    def bound(idx):
        r = measurements.loc[idx]
        return window("NC-F", 0, r.x, r.observed - width, False)

    return bound("57") - bound("55")


print(
    "Half-width for equal individual lower bounds at 40.03 and 58.79 mol% NaF in NaF-CsF",
    brentq(contrast, 0.0, 5.0),
)

# Repeat the isothermal construction using the second reported eutectic.
from calculator.historical import fusion

records = []
for anchor, temp in [(c, Te), (0.270, 948.15)]:
    for salt in ["NaF", "RbF"]:

        def F(t):
            return fusion(salt, t) / (R * t)

        def u(y, t):
            return F(temp) - F(t) + 375 * (1 - y) ** 2 * (1 / temp - 1 / t) / R

        pts = measurements.query('system=="NR-F" and solid==@salt')
        w = anchor if salt == "NaF" else 1 - anchor
        nodes = [(w, 0, 0)]
        for name, row in pts.iterrows():
            y = row.x if salt == "NaF" else 1 - row.x
            lo = u(y, row.observed - 10)
            hi = u(y, row.observed + 10)
            if name == "O6":
                low, high = lo / np.log(y / w), hi / np.log(y / w)
                print(anchor, "first interval", lo / np.log(y / w), hi / np.log(y / w))
                hi = lo
            if name == "446":
                lo = hi
            nodes.append((y, lo, hi))
        nodes.append((1.0, F(temp), F(temp)))
        nodes.sort()
        assert nodes[0][0] == w
        if salt == "NaF":
            second = (nodes[2][1] - nodes[1][1]) / np.log(nodes[2][0] / nodes[1][0])
            records.append(
                dict(
                    c=anchor, Te=temp, first_min=low, first_max=high, second_max=second
                )
            )
            print(
                anchor,
                "second mean for stated endpoint choices",
                (nodes[2][1] - nodes[1][1]) / np.log(nodes[2][0] / nodes[1][0]),
            )
        margin = min(
            b - a - 375 * ((1 - y) ** 2 - (1 - z) ** 2) * (1 / 600 - 1 / temp) / R
            for y, a, _ in nodes
            for z, _, b in nodes
            if y < z
        )
        print(anchor, salt, "minimum strict margin", margin)
        assert margin > 0
        records[-1][salt + "_margin"] = margin
te_cs = LIQUIDS["NC-F"]["T_e"]
m = measurements.loc["55"]
t = m.observed - 10.0
q = window("NC-F", 0, m.x, t, False)
scale = (1 / te_cs - 1 / t) / R
print(
    "NaF-CsF at 58.79 mol% local lower activity increase (%) for -2000 J/mol",
    100 * np.expm1(q - 2000 * scale),
    "offset for zero (J/mol)",
    -q / scale,
)
assert records[0]["first_min"] > records[0]["second_max"]
assert records[1]["first_min"] < records[1]["second_max"]
pd.DataFrame(records).to_csv(paper / "results/eutectic_effect.csv", index=False)
assert round(100 * np.expm1(q - 2000 * scale), 2) == 2.40
assert round(-q / scale) == -2794

"""Attainability, sensitivity to sources, and variations in partial excess entropy."""

import pandas as pd
import numpy as np
from numpy.polynomial import Polynomial
from scipy.optimize import brentq
from scipy.integrate import quad
from bounds import minimum, window
from analysis import LIQUIDS, R, l, D as draft, OUT

examples = []
profiles = []
sequences = []
coordinates = []
predictions = []
states = pd.read_csv(draft / "results/states.csv", dtype={"id": str})
data = states.query("system=='NC-F'").copy()
points = data.set_index("id")
extra = (
    pd.read_csv(draft / "inputs/predictions.csv")
    .query("name=='frozen' and panel=='extra'")
    .set_index("id")
)
for a, b in [
    (points.loc["57"], points.loc["69"]),
    (extra.loc["S07"], points.loc["68"]),
]:
    print(
        a.name,
        b.name,
        "dx",
        abs(a.x - b.x),
        "half temperature separation",
        abs(a.observed - b.observed) / 2,
    )
for removed in ["none", "SP_ref49", "Deadmore"]:
    group = states[states.source != removed]
    err = group["T"] - group.observed
    print(
        "Omit", removed, len(group), "RMS", np.mean(err**2) ** 0.5, "max", max(abs(err))
    )


def source_report(keep, offset=0.0):
    b = data[data.source.isin(keep)].copy()
    b.loc[b.source == "Lipkina", "observed"] += offset
    m, v = minimum("NC-F", 0, b, 23.48)
    moves = [row for row in v if abs(row["step"]) > 1e-10]
    signs = np.sign([row["step"] for row in moves])
    sequences.append(
        dict(
            series=" ".join(keep),
            shift=offset,
            n=len(b),
            bias=(b["T"] - b.observed).mean(),
            minimum=m,
            changes=sum(np.diff(signs) != 0),
        )
    )
    print(
        "Sources",
        keep,
        "offset",
        offset,
        "bias",
        (b["T"] - b.observed).mean(),
        "minimum",
        m,
        "turns",
        sum(np.diff(signs) != 0),
    )
    print(" ".join(f"{row['id']}={row['path']:.6f}" for row in moves))


sources = list(data.source.unique())
for name in sources:
    source_report([name])
source_report(sources[:2])
source_report(sources)
source_report(sources, -4)


# The interpolation uses the observed intervals. It is an
# existence example and has no independent predictive interpretation.
def construct(key, tol, knots, turns, offset=0.0):
    print(key, "tolerance", tol)
    data = states[(states.system == key) & (states.source != "SP_ref49")].copy()
    data.loc[data.source == "Lipkina", "observed"] += offset
    p = LIQUIDS[key]
    c = p["x_e"]
    M, v = minimum(key, 0, data, tol)
    v = pd.DataFrame(v).set_index("id")
    xs = v.loc[knots, "y"].values
    qs = v.loc[knots, "path"].values
    if key == "NC-F" and offset == 0:
        qs[-2] = v.loc["64", "lo"]
        _, original = minimum(key, 0, states[states.system == key], tol)
        archive = pd.DataFrame(original).set_index("id")
        contrast = (archive.loc["68", "path"] - archive.loc["79", "path"]) / np.log(
            archive.loc["68", "y"] / archive.loc["79", "y"]
        )
        assert abs(contrast + 14.70) < 0.005
        print("Historical projection from 79 to 68", contrast)
    print("Area", M, "turns", turns)
    assert np.all(np.diff(xs) > 0)
    dlog = np.diff(np.log(xs))
    slope = np.diff(qs) / dlog
    assert sum(np.diff(np.sign(slope[slope != 0])) != 0) == turns
    assert abs(sum(abs(np.diff(qs))) / 2 - M) < 1e-12

    def q(x):
        if x <= c or x >= 1:
            return 0.0
        j = np.searchsorted(xs, x) - 1
        u = np.log(x / xs[j]) / dlog[j]
        # Reversed form in the last interval avoids cancellation as x tends to 1.
        if j == len(slope) - 1:
            t = -np.log(x) / dlog[j]
            return qs[j] * t**2 * (3 - 2 * t)
        return qs[j] + (qs[j + 1] - qs[j]) * u * u * (3 - 2 * u)

    def f(x):
        if x <= c or x >= 1:
            return 0.0
        return (1 - x) * quad(
            lambda a: q(a) / (1 - a) ** 2,
            c,
            x,
            points=xs[(xs > c) & (xs < x)],
            epsabs=1e-12,
        )[0]

    meta = dict(system=key, tol=tol, shift=offset)
    for name, x, y in zip(knots, xs, qs):
        coordinates.append(dict(**meta, id=name, x=x, q=y))
    for x in np.unique(np.r_[xs, np.linspace(c, 1, 1801)]):
        j = max(0, np.searchsorted(xs, x) - 1)
        u = np.log(x / xs[j]) / dlog[j]
        profiles.append(
            dict(**meta, x=x, q=q(x), delta_Gamma=6 * u * (1 - u) * slope[j])
        )
    for x in np.linspace(c + 0.002, 0.998, 100):
        df = (f(x + 1e-6) - f(x - 1e-6)) / 2e-6
        assert abs(f(x) + (1 - x) * df - q(x)) < 1e-8
    for r in v.itertuples():
        assert r.lo - 1e-10 <= q(r.y) <= r.hi + 1e-10
    X = Polynomial([0, 1])
    Z = X * (1 - X)
    H = Polynomial(p["H"]) + p["strain"] * Z * (X - c) ** 2
    S = Polynomial(p["S"])

    def poly_min(g, a, b):
        critical = [
            t.real for t in g.deriv().roots() if abs(t.imag) < 1e-10 and a < t.real < b
        ]
        return min(g(t) for t in [a, b] + critical)

    # Bound Gamma_ref and the negative correction separately on each knot interval.
    # Temperature endpoints suffice since the reference factor is affine in 1/T.
    bounds = []
    for a, b, m in zip(np.r_[0, xs[:-1]], xs, np.r_[0, slope]):
        lower = min(
            poly_min(1 + Z * (H.deriv(2) / t - S.deriv(2)) / R, a, b)
            for t in [600, 1300]
        ) + min(0, 1.5 * m)
        bounds.append(float(lower))
    assert min(bounds) > 0
    print("Conservative factor bounds", bounds)
    err = []
    for row in data.itertuples():
        i = int(row.x < c)
        T = brentq(lambda t: window(key, i, row.x, t) - q(row.x), 600.0, 1300.0)
        # The inactive salt's correction follows from x*q_A+(1-x)*q_B=f.
        qb = (f(row.x) - row.x * q(row.x)) / (1 - row.x)
        assert (qb if i == 0 else q(row.x)) - window(key, 1 - i, row.x, T) < 1e-9
        predictions.append(dict(**meta, id=row.id, x=row.x, observed=row.observed, T=T))
        err.append(T - row.observed)
    assert abs(max(abs(np.array(err))) - tol) < 1e-8
    examples.append(
        dict(
            **meta,
            M=M,
            reversals=turns,
            min_gamma_bound=min(bounds),
            rms=np.mean(np.square(err)) ** 0.5,
            worst=max(abs(np.array(err))),
        )
    )
    print(
        "Constructed example RMS and maximum",
        np.mean(np.square(err)) ** 0.5,
        max(abs(np.array(err))),
    )


construct("NC-F", 23.48, ["e", "57", "68", "55", "66", "64", "pure"], 3)
construct("NR-F", 23.48, ["e", "O6", "pure"], 1)
for tol in [10, 9.78]:
    construct("NR-F", tol, ["e", "O6", "446", "445", "444", "443", "pure"], 1)

for tol in (20, 23.48):
    a, b = points.loc["69"], points.loc["57"]
    delta = window("NC-F", 0, b.x, b.observed - tol) - window(
        "NC-F", 0, a.x, a.observed + tol
    )
    print("Lower bound on mean correction, 69 to 57", tol, delta / np.log(b.x / a.x))

print("Diagnostic scenario with all Lipkina temperatures shifted by -4 K")
construct("NC-F", 23.48, ["e", "57", "68", "55", "64", "pure"], 2, -4.0)
print("NaF-RbF at the reported preliminary composition", l.liquidus("NR-F", 0.27))


def extrema(modes):
    key = "NC-F"
    c = LIQUIDS[key]["x_e"]

    def change(x):
        return l.correction(key, l.Jet(x, 1), modes)

    grid = np.linspace(c, 1, 5001)
    vals = [change(x).h for x in grid]
    zeros = [
        brentq(lambda x: change(x).h, a, b)
        for a, b, r, s in zip(grid, grid[1:], vals, vals[1:])
        if r * s < 0
    ]
    knots = [c] + zeros + [1.0]
    last = 0.0
    for i, x in enumerate(knots):
        z = change(x)
        q = z.v + (1 - x) * z.d
        yield dict(
            m=modes, order=i, x=x, q=q, increment=q - last, partial_entropy=-R * q
        )
        last = q


changes = [row for m in (3, 2) for row in extrema(m)]
tolerance = []
for key in ["NR-F", "NC-F"]:
    for tol in [20.0, 22.0, 23.48, 24.0, 25.0, 26.0, 27.0, 28.0, 30.0]:
        m, seq = minimum(
            key, 0, states[(states.system == key) & (states.source != "SP_ref49")], tol
        )
        signs = np.sign([r["step"] for r in seq if abs(r["step"]) > 1e-10])
        tolerance.append(
            dict(system=key, tol=tol, minimum=m, changes=sum(np.diff(signs) != 0))
        )
for name, records in [
    ("attainment", examples),
    ("knots", coordinates),
    ("attained_profiles", profiles),
    ("attained_temperatures", predictions),
    ("series", sequences),
    ("turns", changes),
    ("tolerance", tolerance),
]:
    pd.DataFrame(records).to_csv(OUT / (name + ".csv"), index=False)

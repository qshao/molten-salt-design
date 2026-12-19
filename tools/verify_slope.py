"""Check the saved pairs from tabulated data and analytical segment integrals.
No solver and no saltbounds imports. Run from molten-salt-design with Python 3.13.
"""

import csv
from fractions import Fraction
import json
import math
from pathlib import Path

root = Path("results")
R = 8.314462618
data = list(csv.DictReader(Path("src/saltbounds/basin.csv").read_text().splitlines()))
kept = [r for r in data if r["id"] != "B11"]
assert len(kept) == 13
pars = (
    (4755, 215.399, 0.012734, -33.581, 182000),
    (4420, 197.318, 0.016435, -31.966, 0),
)
rows = list(csv.DictReader((root / "slope.csv").read_text().splitlines()))
pairs = json.loads((root / "slope_pairs.json").read_text())
assert len(pairs) == 20


def fusion(i, t):
    a, b, c, d, e = pars[i]
    return a + t * (b + c * t + d * math.log(t)) + e / t


def check(grid, vec, scale, expected, first):
    m = len(grid)
    assert len(vec) == 2 * m + 2 and grid[0] == 0 and grid[-1] == 1
    fields = []
    for start in (0, m):
        k = [vec[start]]
        for j, (x, y) in enumerate(zip(grid, grid[1:])):
            q = vec[start + j + 1]
            assert y > x and abs(q) < 12
            k.append(k[-1] + (y - x) * q)
        fields.append(k)
    assert min(fields[0]) > -4 and min(fields[1]) > 0

    # For KCl use integral -u*k up to x. Reverse knots for LiCl.
    def partial(i, j, x):
        g, k = grid, fields[j]
        if i:
            g, k, x = [1 - z for z in reversed(grid)], k[::-1], 1 - x
        parts = []
        for l, r, a, b in zip(g, g[1:], k, k[1:]):
            if x <= l:
                break
            u = min(x, r) - l
            slope = (b - a) / (r - l)
            parts.append(a * l * u + (a + l * slope) * u * u / 2 + slope * u**3 / 3)
        return -math.fsum(parts)

    for i in (0, 1):
        assert (20926, 17683)[i] + 1000 * R * partial(i, 1, 1 - i) > 0

    def drive(i, x, t):
        return (
            fusion(i, t)
            + R * t * (math.log(x if i else 1 - x) + partial(i, 0, x))
            + 1000 * R * partial(i, 1, x)
        )

    def maxdrive(x, t):
        return max(drive(i, x, t) for i in (0, 1))

    for r in kept:
        x = 1 - float(r["kcl_mol_percent"]) / 100
        t = 273.15 + float(r["liquidus_C"])
        s = int(r["primary"] == "LiCl")
        assert drive(s, x, t - 2 * scale) > 0 and maxdrive(x, t + 2 * scale) < 0
        te = 273.15 + float(r["eutectic_C"])
        # Both drives cross within the interval at the same composition.
        for i in (0, 1):
            assert (
                drive(i, 0.5824, te - 2 * scale) > 0 > drive(i, 0.5824, te + 2 * scale)
            )
        assert (x > 0.5824) == s and (x < 0.581 or x > 0.585)
    # Identify the true invariant by equal chemical potentials at listed T_E.
    t = float(expected["T_E"])
    lo, hi = 0.581, 0.585
    for _ in range(55):
        mid = (lo + hi) / 2
        if drive(0, mid, t) > drive(1, mid, t):
            lo = mid
        else:
            hi = mid
    assert all(abs(drive(i, mid, t)) < 1e-6 for i in (0, 1))
    assert max(abs(t - 273.15 - float(r["eutectic_C"])) for r in kept) < 2 * scale
    u, v = vec[-2:]
    assert (u, v) == (-0.13, -0.19)
    pk = 75030 - 0.44 * 51.287 - 0.08 * 73.597 + 1630 * u
    pl = 68160 - 0.44 * 48.028 - 0.06 * 63.245 + 1770 * v
    for x, q, w, t0, t1 in [
        (first, 1059.07, 1.90, 297.62, 1070.41),
        (0.595, 1216.56, 2.71, 297.73, 1070.51),
        (0.749, 1324.74, 0.92, 297.48, 1070.39),
    ]:
        mass = (1 - x) * 74.551 + x * 42.394
        obs = (
            q * mass
            + (t0 - 298.15) * ((1 - x) * 51.287 + x * 48.028)
            + (1070.51 - t1) * ((1 - x) * 73.597 + x * 63.245)
        )
        model = (1 - x) * (pk + 1000 * R * partial(0, 1, x)) + x * (
            pl + 1000 * R * partial(1, 1, x)
        )
        assert abs(model - obs) < mass * w * scale
    l, r = 600, 1100
    for _ in range(56):
        t = (l + r) / 2
        if maxdrive(0.4, t) > 0:
            l = t
        else:
            r = t
    assert abs(t - float(expected["T"])) < 1e-7
    y = 0.4 / (1 - float(expected["solid_pct"]) / 100)
    assert abs(drive(0, 0.4, 830) - float(expected["K_drive_Jmol"])) < 1e-7
    assert drive(1, y, 830) < 0
    if y > 0.4:
        assert abs(drive(0, y, 830)) < 1e-6 and t > 830
    else:
        assert drive(0, y, 830) < 0 and t < 830
    j = grid.index(0.4)
    gamma = 1 + 0.24 * (fields[0][j] + 1000 / 830 * fields[1][j])
    gk, gl = [
        R * (830 * partial(i, 0, 0.4) + 1000 * partial(i, 1, 0.4)) for i in (0, 1)
    ]
    ge = 0.6 * gk + 0.4 * gl
    assert abs(gamma - float(expected["Gamma"])) < 1e-9
    assert abs(ge - float(expected["Gex400"])) < 1e-7
    assert abs(gl - gk - float(expected["Gex_slope"])) < 1e-7
    assert drive(1, 0.4, 830) < 0
    return t, gamma, ge, gl - gk, drive(0, 0.4, 830)


for p in pairs:
    grid = list(map(lambda z: float(Fraction(z)), p["grid"]))
    a, b = p["pair"]
    assert a[len(grid) :] == b[len(grid) :]
    results = []
    for v, side in zip([a, b], ["low", "high"]):
        (expected,) = [
            r
            for r in rows
            if r["kind"] == ("fixed local" if p["local"] else "common heat")
            and r["first"] == (p["first"] or "250/999")
            and int(r["mesh"]) == p["mesh"]
            and float(r["scale"]) == p["scale"]
            and r["branch"] == side
        ]
        results.append(
            check(
                grid,
                v,
                p["scale"],
                expected,
                float(p["first"]) if p["first"] else 250 / 999,
            )
        )
    assert results[0][0] < 830 < results[1][0]
    diff = [b - a for a, b in zip(*results)]
    if p["local"]:
        assert abs(diff[1]) < 1e-9 and abs(diff[2]) < 1e-7
    assert abs(diff[4] - diff[2] + 0.4 * diff[3]) < 1e-7
    print("Verified", p["mesh"], p["scale"], *[round(z[0], 5) for z in results])

"""Compare two stiffness scalings of a collective displacement. No new parameters."""

from pathlib import Path
import csv
import sys
from dataclasses import replace

import numpy as np

from liquid import R
from references import LI_K, FLINAK

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "microscopic"
sys.path.insert(0, str(PRIOR))
from flinak import pure_fusion

D = np.array(FLINAK.descriptors) ** FLINAK.exponent
A = (D[2] - D[0]) / (D[2] + D[0])
CENTRAL = LI_K.u, LI_K.h, LI_K.j
CASES = ("contact", "bulk")
PAIRS = replace(FLINAK, motif=None)


def fraction(x):
    y = 2 * x - 1
    q = 1 - A * y
    return (1 - y * y) / q, 2 * (A - 2 * y + A * y * y) / q**2, -8 * (1 - A * A) / q**3


def spin(t, h, j):
    # Positive root. The upper endpoint m=1 is on the stable side.
    m = 1.0
    for _ in range(24):
        r = np.tanh((h + j * m) / t)
        step = (m - r) / (1 - j * (1 - r * r) / t)
        m = m - step
        if np.max(abs(step)) < 2e-14:
            break
    else:
        raise ArithmeticError("Ordering root did not converge")
    y = (h + j * m) / t
    v = 1 - m * m
    d = 1 - j * v / t
    if np.any(d <= 0) or np.any(m <= 0):
        raise ArithmeticError("Wrong ordering branch")
    return m, y, v, d


def thermal(t, rho, case, params=CENTRAL):
    """Return g, H, Cp, first and second derivatives in rho and local susceptibility denominator."""
    u, h, j = params
    if case not in CASES:
        raise ValueError("Unknown stiffness scaling")
    k = j * rho if case == "bulk" else j
    m, y, v, d = spin(t, h, k)
    f = u + R * (k * m * m / 2 - t * np.log(np.cosh(y)))
    ent = u - R * (h * m + k * m * m / 2)
    cp = R * y * y * v / d
    for mixed, ref in LI_K.modes:
        for theta, sign in ((mixed, 1), (ref, -1)):
            a = theta / t
            f = f + sign * R * t * np.log(-np.expm1(-a))
            ent = ent + sign * R * theta / np.expm1(a)
            cp = cp + sign * R * (a / (2 * np.sinh(a / 2))) ** 2
    first = f
    second = 0.0
    if case == "bulk":
        first = f - rho * R * j * m * m / 2
        second = -R * j * m * m / d
    return rho * f, rho * ent, rho * cp, first, second, d


def binary(x, t, case, params=CENTRAL):
    rho, dx, dxx = fraction(x)
    g, h, c, first, second, d = thermal(t, rho, case, params)
    return g, h, c, first * dx, first * dxx + second * dx * dx, d


def fusion(t):
    # Same 1987 solid functions as flinak.py, vectorized for the grid
    return (
        14518 + 128.435 * t + 0.008709 * t * t - 21.494 * t * np.log(t) - 265000 / t,
        13763 + 127.035 * t + 0.007211 * t * t - 20.962 * t * np.log(t),
    )


def drives(x, t, case, params=CENTRAL):
    g, _, _, gx, *_ = binary(x, t, case, params)
    a, b = fusion(t)
    return (a + g + (1 - x) * gx + R * t * np.log(x), b + g - x * gx + R * t * np.log(1 - x))


def liquidus(x, case, params=CENTRAL):
    def drive(t):
        return np.maximum(*drives(x, t, case, params))

    low, high = 732.9, 1360.0
    if np.any(drive(low) < 0) or np.any(drive(high) > 0):
        raise ValueError("Liquidus outside interval")
    for _ in range(42):
        mid = (low + high) / 2
        lower = drive(mid) > 0
        low, high = np.where(lower, mid, low), np.where(lower, high, mid)
    return (low + high) / 2


def observations():
    with (PRIOR / "results/rotor_points.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["name"] == "rotor"]
    groups = {}
    for r in rows:
        name = "liquidus" if r["property"] == "T" else "H" + r["T"]
        groups.setdefault(name, []).append(
            tuple(float(r[k]) for k in ("xLi", "T", "observed", "uncertainty"))
        )
    return {k: np.array(v).T for k, v in groups.items()}


def scenarios():
    with (PRIOR / "results/stress.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["name"] == "mean"]
    u, h, j, shift = np.array(
        [[0.0, float(r["h"]), float(r["J"]), float(r["shift"])] for r in rows]
    ).T[:, :, None]
    u = -18670.5 / 4 + shift - thermal(1176.0, 1.0, "contact", (u, h, j))[1]
    assert len(rows) == 441 and np.allclose([u[220, 0], h[220, 0], j[220, 0]], CENTRAL)
    return [(r["i"], r["j"]) for r in rows], (u, h, j)


def output(name, fields, rows):
    with (HERE / "results" / (name + ".csv")).open("w", newline="") as stream:
        w = csv.writer(stream)
        w.writerow(fields.split())
        for row in rows:
            assert len(row) == len(fields.split())
            w.writerow(row)


def score():
    ids, params = scenarios()
    table = []
    details = []
    summary = []
    for name, (x, t, z, b) in observations().items():
        scores = []
        for case in CASES:
            if name == "liquidus":
                pred = liquidus(x, case, params)
            else:
                pred = binary(x, t, case, params)[1]
            r = pred - z
            rms = np.sqrt(np.mean(r * r, axis=1))
            worst = np.max(abs(r), axis=1)
            inside = np.sum(abs(r) <= b, axis=1)
            scores.append((rms, worst))
            n = sum(np.isfinite(b))
            for (i, j), e, w, a in zip(ids, rms, worst, inside):
                table.append([name, case, i, j, e, w, a if n else "", n])
            for row in zip(x, t, z, b, pred[220], r[220]):
                details.append([name, case, *row])
            summary.append(
                [
                    name,
                    case,
                    len(x),
                    rms[220],
                    worst[220],
                    inside[220] if n else "",
                    n,
                    rms.min(),
                    rms.max(),
                    worst.min(),
                    worst.max(),
                ]
            )
        (a, b1), (c, d) = scores
        print(
            name, "contact wins RMS, worst, both", sum(a < c), sum(b1 < d), sum((a < c) & (b1 < d))
        )
    output("scores", "set case i j rms worst inside n_scales", table)
    output("points", "set case xLi T measured scale calculated residual", details)
    output(
        "summary",
        "set case n rms worst inside n_scales min_rms max_rms min_worst max_worst",
        summary,
    )


def stability():
    # Scaled Hessian is finite at pure limits. Test central and inherited sensitivity grid.
    ids, params = scenarios()
    x = np.linspace(0, 1, 101)
    rows = []
    for case in CASES:
        margin = np.full((len(ids), 3), np.inf)
        for t in np.linspace(732.9, 1360, 61):
            _, _, c, _, xx, d = binary(x, t, case, params)
            scaled = 1 + xx * x * (1 - x) / (R * t)
            total = c + x * 64.183 + (1 - x) * 71.965
            margin = np.minimum(
                margin, np.column_stack([np.min(v, axis=1) for v in (scaled, total, d)])
            )
        print(case, "minimum scaled curvature, Cp and D", margin.min(axis=0), margin[220])
        for (i, j), r in zip(ids, margin):
            rows.append([case, i, j, *r])
    output("stability", "case i j min_scaled_curvature min_total_Cp min_denominator", rows)


def ternary(x, t, case, system=FLINAK):
    """Keep the old motif and other pairs fixed. Only modify the Li-K response."""
    if case not in CASES:
        raise ValueError("Unknown stiffness scaling")
    x = np.asarray(x)
    w = D @ x
    rho = 2 * (D[0] + D[2]) * x[0] * x[2] / w
    g, h, c, mu = system.values(x, t)
    if case == "contact":
        return g, h, c, np.array(mu)
    if system.pairs[1] != LI_K:
        raise ValueError("Bulk sensitivity requires reference Li-K coefficients")
    base = thermal(t, rho, "contact")
    bulk = thermal(t, rho, case)
    dg, dh, dc, slope = [bulk[i] - base[i] for i in range(4)]
    # derivative of N*Delta_g(rho(x)), with rho homogeneous of degree one
    drho = 2 * (D[0] + D[2]) * np.array([x[2], 0, x[0]]) / w - rho * D / w
    return g + dg, h + dh, c + dc, np.array(mu) + dg + slope * (drho - rho)


def solid_drives(x, t, case, system=FLINAK):
    mu = ternary(x, t, case, system)[3]
    return from_partials(x, t, mu)


def from_partials(x, t, mu):
    a, b, c = np.log(x) + (pure_fusion(t) + mu) / (R * t)
    return np.array([a, np.logaddexp(b, a - 18895 / (R * t)), np.logaddexp(c, b - 24770 / (R * t))])


def ternary_comparison(system=FLINAK):
    from scipy.optimize import brentq, root

    with (PRIOR / "results/database_comparison.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["case"] == "pair"]
    assert len(rows) == 7
    results = []

    def equal_drives(t):
        def differences(logits):
            p = np.exp([*logits, 0.0])
            v = solid_drives(p / sum(p), t, case, system)
            return v[:2] - v[2]

        ans = root(differences, np.log(np.array([0.465, 0.115]) / 0.42), tol=1e-10)
        assert max(abs(ans.fun)) < 1e-9
        p = np.exp([*ans.x, 0.0])
        x = p / sum(p)
        return solid_drives(x, t, case, system)[2], x

    states = []
    for case in CASES:

        def line(x):
            def drive(t):
                return max(solid_drives(x, t, case, system))

            return brentq(drive, 732.9, 1360)

        t = (
            732.9
            if abs(equal_drives(732.9)[0]) < 1e-9
            else brentq(lambda t: equal_drives(t)[0], 732.9, 900.0)
        )
        residual, (a, b, k) = equal_drives(t)
        assert abs(residual) < 1e-9
        states.append([case, a, b, k, t, line([0.465, 0.115, 0.42])])
        print(
            case, "ternary coexistence", a, b, 1 - a - b, t, "nominal", line([0.465, 0.115, 0.42])
        )
        errors = []
        for row in rows:
            x = np.array([float(row["pct" + s]) / 100 for s in ("Li", "Na", "K")])
            target = float(row["calculation_K"])
            temp = line(x)
            errors.append(temp - target)
            results.append([case, row["group"], *x, target, temp, errors[-1]])
        print("database", np.sqrt(np.mean(np.square(errors))), max(map(abs, errors)))
    suffix = "" if system.motif else "_pairs"
    output("coexistence" + suffix, "case xLi xNa xK T_K nominal_K", states)
    output("ternary" + suffix, "case group xLi xNa xK database_K calculated_K residual_K", results)


if __name__ == "__main__":
    score()
    stability()
    ternary_comparison()
    ternary_comparison(PAIRS)

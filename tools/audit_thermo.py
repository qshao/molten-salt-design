"""Independent Gibbs-energy reconstruction for the LiCl–KCl article.

Only the saved coefficients, observations and reported results are inputs.
All molar energies use J/mol of neutral formula units. Component 0 is KCl.
"""

import csv
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.interpolate import PPoly
from scipy.optimize import brentq, minimize_scalar, root
from scipy.special import xlogy

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
OLD = ROOT / "history/research-cycles/frontiers/results/forecast"
R, T0, Z = 8.314462618, 1070.51, 0.4
I = np.arange(2)
A, B, C, E, F = np.array(
    [
        [4755, 215.399, 0.012734, -33.581, 182000],
        [4420, 197.318, 0.016435, -31.966, 0],
    ]
).T


def table(path):
    with path.open() as fp:
        return list(csv.DictReader(fp))


def read(name, folder=OUT):
    return json.loads((folder / (name + ".json")).read_text())


def check(condition, message):
    if not condition:
        raise ValueError(message)


def error(actual, expected, tol, label):
    gap = np.max(np.abs(np.asarray(actual) - expected))
    check(gap <= tol, f"{label} discrepancy {gap}")
    return gap


def fusion(t):
    return A + B * t + C * t**2 + E * t * np.log(t) + F / t


def hf(t):
    return A - C * t**2 - E * t + 2 * F / t


def integrate(x, k):
    """Two primitives with the endpoint chord removed, so u(0)=u(1)=0."""
    p = PPoly([np.diff(k) / np.diff(x), k[:-1]], x).antiderivative(2)
    slope = p(1.0) - p(0.0)
    p.c[-2] -= slope
    p.c[-1] -= slope * x[:-1]
    return p


def nodes(d):
    x = np.array(d["knots"])
    return x, np.cumsum(np.r_[d["start"], np.diff(x) * d["slopes"]])


class Liquid:
    def __init__(self, x, kf, kh=None, c=0, shift=False):
        self.x = np.asarray(x)
        check(x[0] == 0 and x[-1] == 1 and np.all(np.diff(x) > 0), "invalid knots")
        self.f = integrate(x, kf)
        self.h = integrate(x, 34386 + 2262 * x if kh is None else 1000 * R * kh)
        self.c = c
        tm = np.array([1047.15, 880.15])
        self.shift = shift * fusion(tm) / tm

    def excess(self, x, t, n=0):
        p = (x * (1 - x), 1 - 2 * x, -2)[n]
        return (
            self.h(x, n)
            + R * t * self.f(x, n)
            + self.c * p * (t - T0 - t * np.log(t / T0))
        )

    def molar(self, x, t):
        """Liquid relative to unmixed crystals at this T and P."""
        w = np.array([1 - x, x])
        return (
            w @ (fusion(t) - self.shift * t)
            + R * t * xlogy(w, w).sum()
            + self.excess(x, t)
        )

    def mu(self, x, t):
        return (
            fusion(t)
            - self.shift * t
            + R * t * np.log([1 - x, x])
            + self.excess(x, t)
            + (I - x) * self.excess(x, t, 1)
        )

    def dh(self, x, t):
        d = np.asarray(x)[..., None] - I
        return (
            hf(t)
            + self.h(x)[..., None]
            - d * self.h(x, 1)[..., None]
            + self.c * d**2 * (t - T0)
        )

    def tl(self, x):
        return brentq(lambda t: self.mu(x, t).max(), 600, 1100)

    def curvature(self, x, t):
        return 1 / (x * (1 - x)) + self.excess(x, t, 2) / (R * t)

    def margins(self):
        check(abs(self.c) <= 7, "thermal range")
        # Bound the ideal curvature below on each knot interval.
        x = self.x
        u = np.clip(0.5, x[:-1], x[1:])
        ideal = 1 / (u * (1 - u))
        bound = margin = np.inf
        for t in (600, 1100):
            # For c>=0, omit a nonnegative term. For c<0, use
            # concavity in 1/T. The remaining excess curvature is linear in x.
            k = (
                self.f(x, 2)
                + self.h(x, 2) / (R * t)
                - 2 * min(self.c, 0) * (1 - T0 / t - np.log(t / T0)) / R
            )
            bound = min(bound, np.min(ideal + np.minimum(k[:-1], k[1:])))
            # In T each dissolution enthalpy is concave. Its x derivative
            # vanishes at the pure component end or at a zero of H''.
            b = self.h(x, 2) - 2 * self.c * (t - T0)
            j = np.flatnonzero(b[1:] * b[:-1] < 0)
            pts = np.r_[x, x[j] - b[j] * np.diff(x)[j] / np.diff(b)[j]]
            val = self.dh(pts, t)
            if val.min() < margin:
                i, s = np.unravel_index(val.argmin(), val.shape)
                margin, where = val[i, s], (pts[i], int(s), t)
        check(
            bound > 0 and margin > 0,
            f"unstable or nonordinary melting {bound}, {margin}",
        )
        check(
            min(self.mu(0.582, 600)) > 0 and max(fusion(1100) - self.shift * 1100) < 0,
            "temperature bracket",
        )
        return dict(
            gxx_bound=bound,
            min_dh=margin,
            at_x=where[0],
            salt=("KCl", "LiCl")[where[1]],
            at_K=where[2],
        )

    def identities(self):
        # Derivatives of independently evaluated total and partial potentials.
        maxima = dict(euler=0, gd=0, gh=0, cp=0)
        for x in (0.0, 1.0):
            for t in (600, 1100):
                error(self.excess(x, t), 0, 1e-8, "pure limit")
        for x in (0.03457, 0.23731, 0.4, 0.582, 0.725, 0.96451):
            for t in (620, 830, 1070.51, 1080):
                w = np.array([1 - x, x])
                maxima["euler"] = max(
                    maxima["euler"],
                    error(w @ self.mu(x, t), self.molar(x, t), 1e-8, "Euler"),
                )
                # Centered differences also test across changes of curvature slope.
                dx = 1.0e-6
                d = (self.mu(x + dx, t) - self.mu(x - dx, t)) / (2 * dx * R * t)
                maxima["gd"] = max(maxima["gd"], error(w @ d, 0, 1e-7, "Gibbs-Duhem"))
                error(d, (I - x) * self.curvature(x, t), 2e-5, "activity derivative")
                tc = t + 1e-12j
                h = -t * t * np.imag(self.mu(x, tc) / tc) / tc.imag
                maxima["gh"] = max(
                    maxima["gh"], error(h, self.dh(x, t), 1e-7, "Gibbs-Helmholtz")
                )
                dt = 0.25
                cp = (
                    -t
                    * (
                        self.excess(x, t + dt)
                        - 2 * self.excess(x, t)
                        + self.excess(x, t - dt)
                    )
                    / dt**2
                )
                maxima["cp"] = max(
                    maxima["cp"], error(cp, self.c * x * (1 - x), 1e-6, "excess Cp")
                )
        return maxima

    def eutectic(self):
        sol = root(lambda z: self.mu(*z), [0.582, 625], tol=1e-11)
        x, t = sol.x
        error(self.mu(x, t), 0, 1e-6, "eutectic")
        check(0 < x < 1 and 600 < t < 1100, "invariant outside domain")
        heat = (
            (1 - x) * hf(t)[0]
            + x * hf(t)[1]
            + self.h(x)
            + self.c * x * (1 - x) * (t - T0)
        )
        entropy = -self.molar(x, t + 1.0e-12j).imag / 1.0e-12
        error(heat, t * entropy, 1e-6, "latent heat")
        check(heat > 0, "negative latent heat")
        return dict(xe=x, te=t, latent=heat)

    def split(self):
        """Compare all liquid compositions, both pure solids and the feed."""
        t = 830

        def feed(x):
            amount = Z / x if x >= Z else (1 - Z) / (1 - x)
            return amount * self.molar(x, t)

        initial = feed(Z)
        trials = [(initial, Z), (0.0, None)]
        for bounds in [(0, Z), (Z, 1)]:
            p = minimize_scalar(
                feed, bounds=bounds, method="bounded", options={"xatol": 1e-14}
            )
            check(p.success, "minimum")
            trials.append((p.fun, p.x))
        best, x = min(trials, key=lambda pair: pair[0])
        check(x is not None and x >= Z, "unexpected solid at feed")
        mu = self.mu(Z, t)
        check(mu[1] < 0, "LiCl supersaturation")
        # Compare direct minimization to the common tangent and material balance.
        sat = brentq(lambda y: self.mu(y, t)[0], 1e-9, 1 - 1e-9)
        xl = max(Z, sat)
        error(x, xl, 1e-7, "Gibbs minimum")
        error(best, feed(xl), 1e-8, "crystallization work")
        frac = 1 - Z / xl
        check(
            (frac > 0) == (mu[0] > 0) and self.mu(xl, t).max() < 1e-6,
            "solid equilibrium",
        )
        error(
            [(1 - frac) * (1 - xl) + frac, (1 - frac) * xl],
            [1 - Z, Z],
            1e-12,
            "balances",
        )
        return dict(
            mu=mu[0],
            muLi=mu[1],
            x_sat=sat,
            xl=xl,
            solid_pct=100 * frac,
            work=feed(xl) - initial,
        )


def archive():
    # The final two entries are calorimeter offsets, not fusion energy shifts.
    base = read("saturation_curves")[0]["grid"]
    packs = [
        ("curves", "examples"),
        ("pair_curves", "pairs"),
        ("slope_pairs", "slope"),
        ("saturation_curves", "saturation"),
        ("thermal_curves", "thermal_paths"),
    ]
    groups = {name: read(p) for p, name in packs}
    groups.update(read("matched_curves"))
    for name, records in groups.items():
        rows = table(OUT / (name + ".csv"))
        j = 0
        for r in records:
            x = np.array([float(Fraction(z)) for z in r.get("grid", base)])
            shifted = r.get("shift", False) or r.get("options", {}).get("shift", False)
            for v in r["pair"] if "pair" in r else [r["values"]]:
                k = np.array(v[:-2]).reshape(-1, len(x))
                if name != "thermal_paths":
                    k = np.cumsum(k * np.r_[1, np.diff(x)], axis=1)
                liquid = Liquid(x, *k, c=r.get("c", 0), shift=shifted)
                yield name, j, liquid, rows[j], r
                j += 1
        check(j == len(rows), name)
    yield "basin", 0, Liquid(*nodes(read("basinproof", OLD)["solution"])), {}, {}
    joint = read("jointproof", OLD)["solution"]
    check(joint["g"]["knots"] == joint["h"]["knots"], "joint mesh")
    yield "joint", 0, Liquid(*nodes(joint["g"]), nodes(joint["h"])[1]), {}, {}
    pair = next(
        r for r in read("opponents", OLD) if r["name"] == "B11" and r["L"] == 24
    )
    for j, d in enumerate(pair["sides"]):
        yield "S2", j, Liquid(*nodes(d)), dict(TL=d["T"]), {}
    x = np.array([0.0, 1.0])
    # S^E = x(1-x)(-7.627 + 4.958x), f = -S^E/R.
    yield (
        "SP",
        0,
        Liquid(x, (6 * 4.958 * x - 2 * (7.627 + 4.958)) / R),
        dict(TL=830.26964, solid_pct=0.08217, work=-0.00287),
        {},
    )


def audit(name, j, liquid, row, rec):
    key = f"{name}-{j + 1}"
    stats = dict(
        record=key,
        c=liquid.c,
        **liquid.margins(),
        **liquid.identities(),
        **liquid.eutectic(),
        **liquid.split(),
    )
    data = table(ROOT / "src/saltbounds/basin.csv")
    if name == "pairs":
        data = [r for r in data if r["id"] in rec["train"]]
    elif name not in ("examples", "thermal_paths", "SP", "basin", "joint"):
        data = [r for r in data if r["id"] != "B11"]
    errors = []
    wrong = []
    for obs in data:
        x = 1 - float(obs["kcl_mol_percent"]) / 100
        t = liquid.tl(x)
        s = int(liquid.mu(x, t).argmax())
        error(liquid.mu(x, t).max(), 0, 1e-6, "saturation")
        check(s == (x > stats["xe"]), "branch order")
        if s != (obs["primary"] == "LiCl"):
            wrong.append(obs["id"])
        errors.append(t - float(obs["liquidus_C"]) - 273.15)
    stats.update(
        n=len(data),
        wrong_primary=" ".join(wrong),
        rms=np.mean(np.square(errors)) ** 0.5,
        worst=max(map(abs, errors)),
        TL=liquid.tl(Z),
        Gamma=0.24 * liquid.curvature(Z, 830),
    )
    if name != "SP":
        check(stats["worst"] < 2 and not wrong, key + " liquidus")
        if len(data) == 14:
            check(stats["solid_pct"] == 0, "all 14 include B11")
    else:
        check(wrong == ["B6"], "reference branch")
        error(stats["rms"], 10.61, 0.005, "reference RMS")
        error(stats["worst"], 19.90, 0.005, "reference maximum")
    for x in (0.4, 0.725):
        t = liquid.tl(x)
        s = int(x > stats["xe"])
        slope = R * t * t * (s - x) * liquid.curvature(x, t) / liquid.dh(x, t)[s]
        numerical = (liquid.tl(x + 1.0e-6) - liquid.tl(x - 1.0e-6)) / 2.0e-6
        error(numerical / slope, 1, 5e-6, "liquidus slope")
    # Compare with reported calculations, including the two different conventions
    # for fractions of solid (fraction vs percent).
    stats["aK"] = np.exp(
        (liquid.mu(0.582, 900)[0] - fusion(900)[0] + 900 * liquid.shift[0]) / (900 * R)
    )
    query = dict(calibration=0.582, B11=0.4, set1=0.8).get(rec.get("case"), Z)
    predicted = dict(
        stats,
        T=liquid.tl(query),
        final_rms=stats["rms"],
        final_max=stats["worst"],
        max_final=stats["worst"],
        err=stats["worst"],
        a900=stats["aK"],
        K_drive_Jmol=stats["mu"],
        solid830=stats["solid_pct"] / 100,
        T_E=stats["te"],
        H582=liquid.h(0.582),
        H400=liquid.h(Z),
        S400=-R * liquid.f(Z),
        min_dissolution=stats["min_dh"],
    )
    for q in (
        "mu",
        "TL",
        "solid_pct",
        "work",
        "xe",
        "te",
        "rms",
        "final_max",
        "max_final",
        "err",
        "final_rms",
        "Gamma",
        "K_drive_Jmol",
        "solid830",
        "T_E",
        "latent",
        "aK",
        "a900",
        "H582",
        "H400",
        "S400",
        "min_dissolution",
        "x_sat",
        "T",
    ):
        if row.get(q) not in (None, "") and not (q == "T" and name == "examples"):
            error(
                predicted[q],
                float(row[q]),
                5.01e-6 if name == "SP" else 1e-6,
                key + " " + q,
            )
    if name in ("basin", "joint"):
        for r in table(OLD / (name + "_curve.csv")):
            x, t = float(r["x"]), float(r["T"])
            if x in (0, 1):
                error(fusion(t)[int(x)], 0, 1e-5, "melting point")
            else:
                error(liquid.mu(x, t).max(), 0, 1e-5, "figure curve")
    melting_heat(liquid, stats)
    return stats


def pure_cp(t):
    return np.array([73.597, 67.693 - 0.00946 * (t - 600)])


def solid_cp(t):
    return pure_cp(t) - (-E - 2 * C * t - 2 * F / t**2)


def path(liquid, stats, z):
    """Follow equilibrium dissolution of LiCl(s) from the eutectic to z."""
    from scipy.integrate import quad

    xe = stats["xe"]
    check(z >= xe, "LiCl arm")

    def heat_rate(x):
        t = liquid.tl(x)
        m = (1 - z) / (1 - x)
        dh = liquid.dh(x, t)[1]
        slope = R * t * t * (1 - x) * liquid.curvature(x, t) / dh
        cp = np.array([1 - x, x]) @ pure_cp(t) + liquid.c * x * (1 - x)
        rate = (m * cp + (1 - m) * solid_cp(t)[1]) * slope + m * dh / (1 - x)
        check(rate > 0, "heat on melting")
        return rate

    integral = quad(
        heat_rate, xe, z, points=liquid.x[(xe < liquid.x) & (liquid.x < z)], epsabs=1e-7
    )[0]
    first = (1 - z) / (1 - xe) * stats["latent"]
    return first, first + integral


def melting_heat(liquid, stats):
    key = stats["record"]
    if key in ("saturation-1", "saturation-2", "thermal_paths-9"):
        i = ("saturation-1", "saturation-2", "thermal_paths-9").index(key)
        row = table(OUT / "heat_comparison.csv")[i]
        mass = 0.405 * 74.551 + 0.595 * 42.394
        expected = mass * np.array([row["first"], row["total"]], float)
        error(path(liquid, stats, 0.595), expected, 1e-5, "two-phase heat")
    if key in ("examples-55", "examples-56"):
        sign = -1 if key == "examples-55" else 1
        rows = [r for r in table(OUT / "latent.csv") if int(r["sign"]) == sign]
        check(len(rows) == 3, "heating paths")
        for r in rows:
            z = float(r["z"])
            error(stats["te"], float(r["te"]), 1e-6, "melting onset")
            expected = np.array([r["first_Jmol"], r["total_Jmol"]], float)
            if abs(z - stats["xe"]) < 1e-6:
                error(stats["latent"], expected, 1e-5, "isothermal heat")
            else:
                error(path(liquid, stats, z), expected, 1e-5, "off-eutectic heat")


def solid_minima(mu, t, w):
    """Lowest solid Gibbs energy above the liquid tangent in each terminal well."""
    check(w > 2 * R * t, "regular solid regime")
    # Both interaction energies give W>2RT. The middle stationary point
    # between the spinodals can only be a maximum. Reflect for the LiCl well.
    a = 0.5 * (1 - np.sqrt(1 - 2 * R * t / w))
    wells = []
    for i in (0, 1):

        def slope(u):
            return R * t * np.log(u / (1 - u)) + w * (1 - 2 * u) + mu[i] - mu[1 - i]

        u = brentq(slope, 1e-60, a, xtol=1.0e-45) if slope(a) > 0 else a
        gap = (
            R * t * ((1 - u) * np.log1p(-u) + u * np.log(u))
            + w * u * (1 - u)
            - (1 - u) * mu[i]
            - u * mu[1 - i]
        )
        wells.append((gap, u if i == 0 else 1 - u))
    return sorted(wells)


def solids():
    # First two functions use all mixtures, remaining four omit B11.
    curves = [(Liquid(*nodes(r)), r["W"], r) for r in read("regular_positive", OLD)]
    for r, row in zip(read("crystal_curves"), table(OUT / "crystals.csv"), strict=True):
        check(
            r["W"] == int(row["W"]) and r["sign"] == int(row["sign"]),
            "crystal identity",
        )
        curves.append((Liquid(np.array(r["knots"]), np.array(r["k"])), r["W"], row))
    check(len(curves) == 6, "solid solutions")
    for liquid, w, row in curves:
        liquid.margins()
        liquid.identities()

        def wells(x, t):
            return solid_minima(liquid.mu(x, t), t, w)

        def tl(x):
            return brentq(lambda t: wells(x, t)[0][0], 600, 1100)

        if "solid" in row:
            xe, te = float(row["xe"]), float(row["te"])
            error(tl(Z), float(row["liquidus"]), 1e-6, "omitted feed")
            xl = float(row["xl"])
            (gap, y), _ = wells(xl, 830)
            if row["y"]:
                error(gap, 0, 1e-6, "common tangent")
                error(y, float(row["y"]), 1e-10, "crystal composition")
                fs = float(row["solid"])
                error((1 - fs) * xl + fs * y, Z, 1e-10, "two-phase balance")
                gs = R * 830 * (np.log([1 - y, y])) + w * np.array([y**2, (1 - y) ** 2])
                error(gs, liquid.mu(xl, 830), 1e-5, "solid chemical potentials")
            else:
                check(gap > 0 and xl == Z and float(row["solid"]) == 0, "unstable feed")
            for obs in table(ROOT / "src/saltbounds/basin.csv"):
                if obs["id"] != "B11":
                    t = tl(1 - float(obs["kcl_mol_percent"]) / 100)
                    error(t, 273.15 + float(obs["liquidus_C"]), 2, "regular liquidus")
        else:
            xe, te = row["xE"], row["TE"]
            for r in table(OLD / "regular_curves.csv"):
                if int(r["W"]) != w:
                    continue
                (gap, y), _ = wells(float(r["x"]), float(r["T"]))
                error(gap, 0, 1e-5, "regular curve")
                if abs(float(r["gap"])) > 1e-6:
                    error(y, float(r["y"]), 1e-7, "regular composition")
        error([p[0] for p in wells(xe, te)], 0, 1e-5, "two solid tangents")
    print("Checked regular solid solutions for", len(curves), "liquids.")


def forecasts():
    """Check the two joint realizations without using the search routines."""
    data = table(ROOT / "src/saltbounds/basin.csv")
    retained = {"B3", "B4", "B7", "B10", "B11", "B12", "B13"}
    output = []
    for r in read("midpoint_curves"):
        mode = r["mode"]
        fixed = mode == "fixed"
        targets = {
            a["target" if fixed else "key"]: float(a["forecast" if fixed else "mid"])
            for a in table(
                OLD / "design_predict24.csv" if fixed else OUT / "joint_design.csv"
            )
        }
        grid = np.array([float(Fraction(q)) for q in r["grid"]])
        v = np.array(r["values"])
        k = np.cumsum(v[:-2].reshape(-1, len(grid)) * np.r_[1, np.diff(grid)], axis=1)
        check(
            len(k) == (1 if fixed else 2)
            and np.max(abs(np.diff(k) / np.diff(grid))) < (24 if fixed else 12),
            "curvature slopes",
        )
        liquid = Liquid(grid, *k)
        liquid.margins()
        liquid.identities()
        te = liquid.eutectic()["te"]
        if not fixed:
            check(max(abs(v[-2:])) < 1, "pure transfers")
            solid = np.array([51.287, 48.028])
            melt = np.array([73.597, 63.245])
            pure = (
                np.array([75030, 68160])
                - 0.44 * solid
                - [0.08, 0.06] * melt
                + v[-2:] * [1630, 1770]
            )
            for x, q, w, start, end in [
                (250 / 999, 1059.07, 1.9, 297.62, 1070.41),
                (0.595, 1216.56, 2.71, 297.73, 1070.51),
                (0.749, 1324.74, 0.92, 297.48, 1070.39),
            ]:
                weights = np.array([1 - x, x])
                mass = weights @ [74.551, 42.394]
                calc = weights @ (
                    pure - (start - 298.15) * solid - (T0 - end) * melt
                ) + liquid.h(x)
                error(calc / mass, q, w, "mixture transfer")
        for obs in data:
            key = obs["id"]
            x = 1 - float(obs["kcl_mol_percent"]) / 100
            t = liquid.tl(x)
            if key in retained:
                error(t, 273.15 + float(obs["liquidus_C"]), 2, "retained temperature")
                if not fixed:
                    error(te, 273.15 + float(obs["eutectic_C"]), 2, "retained arrest")
                continue
            error(t, targets[key], 0.1, "midpoint reconstruction")
            output.append(
                dict(
                    mode=mode,
                    id=key,
                    x=round(x, 6),
                    mid=round(targets[key], 8),
                    liquidus=round(t, 8),
                    delta=round(t - targets[key], 8),
                    error=round(t - 273.15 - float(obs["liquidus_C"]), 8),
                )
            )
    check(len(output) == 14, "two sets of seven")
    with (OUT / "midpoint_liquids.csv").open("w") as fp:
        writer = csv.DictWriter(fp, fieldnames=output[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(output)
    for mode in ("fixed", "shared"):
        errors = np.array([r["error"] for r in output if r["mode"] == mode])
        print(
            mode,
            "RMS, worst, within 2 K",
            np.mean(errors**2) ** 0.5,
            abs(errors).max(),
            sum(abs(errors) <= 2),
        )


def main():
    # Lowest liquid Cp is bounded by the smaller pure value minus |c|/4.
    # The implied solid Cp uses the same fusion functions throughout.
    check(np.min(pure_cp(1100)) - 7 / 4 > 0, "liquid Cp")
    check(np.min(pure_cp(1100) + E + 2 * C * 600) > 0, "solid Cp")
    forecasts()
    solids()
    results = []
    for args in archive():
        try:
            results.append(audit(*args))
        except Exception as exc:
            raise ValueError(f"{args[0]} row {args[1] + 1}") from exc
    check(len(results) == 180, "record count")
    for key in ("gxx_bound", "min_dh", "latent", "euler", "gd", "gh", "cp"):
        q = (min if key in ("gxx_bound", "min_dh", "latent") else max)(
            results, key=lambda r: r[key]
        )
        print(key, q[key], q["record"])
    with (OUT / "thermodynamics.csv").open("w") as fp:
        writer = csv.DictWriter(fp, fieldnames=results[0], lineterminator="\n")
        writer.writeheader()
        for r in results:
            writer.writerow(
                {
                    k: format(v, ".10g") if isinstance(v, float) else v
                    for k, v in r.items()
                }
            )
    print(f"Checked {len(results)} liquid records.")


if __name__ == "__main__":
    main()

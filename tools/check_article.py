"""Compare printed article and SI values with independent thermodynamic identities."""

import csv
import json
import math
import re
import subprocess
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "paper"
ARCHIVE = ROOT / "history/research-cycles/frontiers/results/forecast"
R = 8.314462618


def data(name, folder=ROOT / "results"):
    with (folder / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def table(name):
    text = (PAPER / (name + ".tex")).read_text()
    text = text.replace("$-$", "-").replace("$+$", "+")
    return [line.removesuffix(r" \\").split(" & ") for line in text.splitlines()]


def check(condition, message):
    if not condition:
        raise ValueError(message)


def compare(printed, values, location):
    for cell, value in zip(printed, values, strict=True):
        precision = len(cell.partition(".")[2])
        if not math.isfinite(value) or not math.isfinite(float(cell)) or abs(float(cell) - value) > 0.5 * 10 ** (-precision) + 1e-8:
            raise ValueError(f"{location} shows {cell}, calculated {value}")


def fusion(li, t):
    a, b, c, e, f = (
        (4755, 215.399, 0.012734, -33.581, 182000),
        (4420, 197.318, 0.016435, -31.966, 0),
    )[li]
    return a + t * (b + c * t + e * math.log(t)) + f / t


def saturation():
    observations = table("observations")
    check(len(observations) == 14, "Table S3 sample count")
    for obs, row in zip(observations, table("activities"), strict=True):
        x, t = map(float, obs[1:3])
        li = x > 0.58
        check(row[:2] == [obs[1], "LiCl" if li else "KCl"], obs[0])
        xi = x if li else 1 - x
        h = (1 - xi) ** 2 * ((-17570 if li else -17193) - 754 * x)
        a = math.exp(-fusion(li, t) / (R * t))
        # The inferred entropy decreases with saturation temperature.
        s = [(h + fusion(li, u)) / u + R * math.log(xi) for u in (t, t + 2, t - 2)]
        compare(row[2:], [a, a / xi, *s], "Table S2 " + obs[0])
    for omit in (None, "B11"):
        arrests = [float(r[3]) for r in observations if r[0] != omit]
        check(
            (max(arrests) - 2, min(arrests) + 2) == (624.15, 625.15), "Arrest interval"
        )
    return {r[0]: r for r in observations}


def score(errors):
    return math.sqrt(sum(e * e for e in errors) / len(errors)), max(map(abs, errors))


def deviations(obs):
    for joint in (False, True):
        rows = data("joint_design") if joint else data("design_predict24", ARCHIVE)
        printed = {r[0]: r for r in table("joint-design")} if joint else obs
        errors = []
        for r in rows:
            key = r["key" if joint else "target"]
            lo, hi = [float(r[k]) for k in (("lo", "hi") if joint else ("low", "high"))]
            mid, bound = (hi + lo) / 2, (hi - lo) / 2 + 2
            err = mid - float(obs[key][2])
            errors.append(err)
            check(obs[key][4] != "Retained" and bound < 10, key)
            if joint:
                compare(printed[key][2:], [lo, hi, mid, bound, err], "Table S13 " + key)
            else:
                compare(printed[key][4:], [lo, hi, mid, err, bound], "Table S3 " + key)
        check(len(errors) == 7, "Omitted sample count")
        compare(
            ["2.60", "4.50"] if joint else ["2.53", "3.55"],
            score(errors),
            "Seven mixtures",
        )
    rows = data("historical")
    check(len(rows) == 21, "Historical sample count")
    for method, r in zip(
        ("forecast", "linear", "PCHIP", "study38_resid", "SP_resid", "study38", "SP"),
        table("controls"),
        strict=True,
    ):
        errors = [float(v[method]) - float(v["obs"]) for v in rows]
        compare(r[-1].split(" / "), score(errors), "Table S8 " + method)
        if method == "forecast":
            check(sum(abs(e) < 10 for e in errors) == 15, "Historical deviations")


def widths():
    bounds = {}
    for row, r in zip(table("widths"), data("transfer_bounds"), strict=True):
        a, b, lo, hi = [float(r[k]) for k in ("a", "b", "lo", "hi")]
        compare(row[2:4], [a, b], "Table 1a")
        bounds[r["limit"], r["mode"]] = b - a, hi - lo
        compare(
            row[-1].split("--"),
            [math.floor(10 * (b - a)) / 10, math.ceil(10 * (hi - lo)) / 10],
            "Table 1a bounds",
        )
    cases = {
        (r["limit"], r["early_K"], r["first_x"]): r
        for r in data("transfer_sensitivity")
    }
    for row in table("transfer-sensitivity"):
        key = row[0], row[1].lower(), row[2].strip("$").removeprefix("0")
        r = cases.pop(key)
        i, o, j, p = [
            float(r[k])
            for k in (
                "thermal_inner",
                "thermal_outer",
                "combined_inner",
                "combined_outer",
            )
        ]
        if r["early_K"] == "2" and r["first_x"] == "250/999":
            check(
                (i, o) == bounds[r["limit"], "free"]
                and (j, p) == bounds[r["limit"], "shared"],
                "Tables 1a and S15",
            )
        compare(
            [v for cell in row[3:] for v in cell.split("--")],
            [i, o, j, p, 100 * (1 - p / i), 100 * (1 - j / o)],
            "Table S15",
        )
    check(not cases, "Unprinted sensitivity cases")
    profiles = data("fixed_profile")
    for row, constraint in zip(table("profile"), ("H", "HS", "HSk"), strict=True):
        t1, t2 = sorted(float(r["TL"]) for r in profiles if r["fixed"] == constraint)
        compare(row[1:], [t1, t2, t2 - t1], "Table 1b")


def phase_pairs():
    selected = [
        r
        for r in data("slope")
        if (r["first"], r["mesh"], r["scale"]) == ("250/999", "200", "1")
    ]
    pairs = [[r for r in data("variable_heat") if r["first"] == "250/999"]]
    pairs.extend(
        [r for r in selected if r["kind"] == kind]
        for kind in ("common heat", "fixed local")
    )
    for row, pair in zip(table("phase-pairs"), pairs, strict=True):
        a, b = sorted(pair, key=lambda r: float(r["T"]))
        t1, t2 = float(a["T"]), float(b["T"])
        h = float(b["K_partialH"]) - float(a["K_partialH"])
        s = -830 * (float(b["K_partialS"]) - float(a["K_partialS"]))
        mu = R * 830 * math.log(float(b["K_activity"]) / float(a["K_activity"]))
        check(abs(h + s - mu) < 1e-7, "KCl activity ratio")
        compare(
            row[1:], [t1, t2, t2 - t1, h, s, mu, float(b["solid_pct"])], "Table S18"
        )
    for r in pairs[-1]:
        (phase,) = [
            v
            for v in data("saturation")
            if v["case"] == "original" and v["liquid"] == r["branch"]
        ]
        x, t = float(phase["x_sat"]), float(r["T"])
        solid = 100 * max(0, 1 - 0.4 / x)
        check(abs(solid - float(r["solid_pct"])) < 1e-7, "LiCl balance")
        partial_g = float(r["Gex400"]) - 0.4 * float(r["Gex_slope"])
        mu = fusion(False, 830) + R * 830 * math.log(0.6) + partial_g
        check(abs(mu - float(phase["mu"])) < 1e-6, "KCl tangent intercept")
        at_t = (
            fusion(False, t)
            + R * t * math.log(0.6)
            + float(r["K_partialH"])
            - t * float(r["K_partialS"])
        )
        check(abs(at_t) < 1e-6, "KCl saturation")
        compare(["0.67" if mu > 0 else "0.00"], [solid], "Phase fraction")


def equilibrium_compositions():
    """Distinguish KCl saturation in Table S17 from the equilibrium feed split."""
    si = (PAPER / "supporting.tex").read_text()
    check(r"$x_{\rm sat,A}$ & $x_{\rm sat,B}$" in si, "Table S17 headings")
    cases = data("saturation")
    balances = {
        r["record"]: r for r in data("thermodynamics")
        if r["record"].startswith("saturation-")
    }
    z = 0.400
    for row, case in zip(
        table("sensitivity"), ("original", "standards", "smooth", "offset"), strict=True
    ):
        pair = [r for r in cases if r["case"] == case]
        a, b = sorted(pair, key=lambda r: float(r["TL"]))
        xa, xb = float(a["x_sat"]), float(b["x_sat"])
        check(xa < z < xb, "Table S17 saturation compositions")
        compare(
            row[1:], [float(a["TL"]), float(b["TL"]), xa, xb, 100 * (1 - z / xb)],
            "Table S17 " + case,
        )
    for index, r in enumerate(cases, 1):
        balance = balances[f"saturation-{index}"]
        xs = float(r["x_sat"])
        xl = max(z, xs)
        check(abs(xs - float(balance["x_sat"])) < 1e-9, "KCl saturation")
        check(abs(xl - float(balance["xl"])) < 1e-9, "Equilibrium liquid composition")
        check(abs(100 * (1 - z / xl) - float(r["solid_pct"])) < 1e-7, "Pure KCl balance")

    # For a KCl-rich solid solution y is its LiCl mole fraction.
    for r in data("crystals"):
        if r["sign"] == "-1":
            check(float(r["solid"]) == 0 and float(r["xl"]) == z, "Liquid region")
            continue
        xl, y = float(r["xl"]), float(r["y"])
        fraction = (xl - z) / (xl - y)
        check(abs(fraction - float(r["solid"])) < 1e-9, "Solid solution balance")
        printed = {"24700": "2.11", "100000": "2.10"}[r["W"]]
        compare([printed], [100 * fraction], "Section S5 solid percentage")
        check(printed + r"~mol\% of the feed" in si or printed + r"~mol\%, respectively" in si,
              "Section S5 solid amount")
    compare(["42"], [-R * 830 * math.log(0.9940)], "KCl solid activity correction")


def transfer_margins():
    """Test the fixed pair against both LiCl heat capacity conventions in S8."""
    # Replacing the constant affects the pure and mixture drop corrections.
    # The common target cancels, leaving x times the end-temperature difference.
    cp = 67.693 - 0.00946 * (1070.51 - 600)
    compare(["63.2419754"], [cp], "LiCl heat capacity at the calorimeter")
    for row, end, excess in zip(
        data("transfer_residuals"), (1070.41, 1070.51, 1070.39), ("3.80", None, "32.5"),
        strict=True,
    ):
        x, width, residual = (float(row[k]) for k in ("x", "width", "residual"))
        compare(["8.31"], [1e5 * (width - abs(residual))], "Original margin in 1e-5 J/mol")
        alternate = residual + x * (end - 1070.57) * (cp - 63.245)
        if excess is None:
            check(abs(alternate) < width, "Middle transfer")
        else:
            compare([excess],
                    [1e5 * (abs(alternate) - width)], "Alternate excess in 1e-5 J/mol")


def calorimetry():
    for row, name, unit in zip(
        table("liquids"), ("basin_curve", "joint_curve"), (1000, 1), strict=True
    ):
        (r,) = [r for r in data(name, ARCHIVE) if float(r["x"]) == 0.582]
        h, s = float(r["H"]) / unit, float(r["S"])
        compare(
            row[1:6], [float(r["T"]), h, s, h - 0.630 * s, h - 0.900 * s], "Table 2"
        )
    text = (PAPER / "supporting.tex").read_text()
    cp = re.findall(r"^(\d{3}\.\d+) &([\d.]+)&[\d.]+&([\d.]+)", text, re.M)
    check(len(cp) == 8, "Table S7 heat capacity count")
    for row in table("thermal"):
        name = {"Final": "variable", "Both": "both", "Eq. (8)": "fixed"}[row[0]]
        (r,) = [
            v for v in data("thermal_paths") if v["name"] == name and v["c"] == row[1]
        ]
        compare(
            row[2].split(" / ") + row[3:6],
            [float(r[k]) for k in ("rms", "err", "earlier", "aHot")]
            + [float(r["latent"]) / 1000],
            "Table S12",
        )
        errors = []
        for t, measurement, printed in cp:
            ideal = 0.593 * (67.693 - 0.00946 * (float(t) - 600)) + 0.407 * 73.597
            compare([printed], [ideal], "Table S7")
            errors.append(ideal + float(r["c"]) * 0.593 * 0.407 - float(measurement))
        compare(row[-1].split(" / "), score(errors), "Table S12")
    for row, r in zip(table("heating"), data("heat_comparison"), strict=True):
        tl, te, f, q1, q2, q3 = [
            float(r[k]) for k in ("tl", "te", "fraction", "first", "full", "total")
        ]
        z = 0.595
        c = 7 if r["model"] == "Both +7" else 0
        cp_mean = (
            z * (67.693 - 0.00946 * ((te + tl) / 2 - 600))
            + (1 - z) * 73.597
            + c * z * (1 - z)
        )
        sensible = (tl - te) * cp_mean / ((1 - z) * 74.551 + z * 42.394)
        check(abs(q3 - q2 - sensible) < 1e-6, "Sensible heat")
        compare(row[1:], [tl, 100 * f, q1, q2, q3], "Table S19")


def references():
    examples = data("examples")
    modes = {
        "Eq. (8)": "fixed",
        "Tabulated": "printed",
        "Text": "prose",
        "Shared I": "shared",
        "Shared II": "shared",
    }
    for row in table("joint-events"):
        mode = modes[row[0]]
        direction = "1" if row[0] == "Shared II" else "-1"
        (r,) = [
            r
            for r in examples
            if r["mode"] == mode
            and r["L"] == row[1]
            and r["event_width"]
            and float(r["event_width"]) == float(row[2])
            and r["direction"] == direction
            and r["shift"] == "False"
            and r["x"] == "0.582"
        ]
        compare(
            [row[3], *row[4].split(" / "), *row[5].split(" / "), row[6]],
            [
                float(r[k])
                for k in ("te", "final_rms", "final_max", "early_rms", "early_max")
            ]
            + [float(r["H582"]) / 1000],
            "Table 3",
        )
        if mode == "shared":
            compare(
                row[7].split(", "),
                [1.630 * float(r["Kref"]), 1.770 * float(r["Liref"])],
                "Table 3 references",
            )
    text = (PAPER / "supporting.tex").read_text()
    values = [int(v) for v in re.findall(r"^(?:Zero|\$.*?\$) &(\d+)\\\\", text, re.M)]
    bounds = [
        math.ceil(float(r["hi"]) - float(r["lo"]))
        for r in data("calibration")
        if r["mesh"] == "200"
        and r["objective"] not in ("Li displacement", "three integral heats")
    ]
    check(values == bounds, "Table S9 reference bounds")
    rows = re.findall(
        r"^(1[34]) & ([\d.]+) & (\d+) & \[([\d.]+), ([\d.]+)\] & \[(-?\d+), (-?\d+)\]",
        text.replace("$", ""),
        re.M,
    )
    check(len(rows) == 4, "Table S14 row count")
    for count, x, t, gmin, gmax, dmin, dmax in rows:
        tests = [
            r
            for r in data("factor")
            if r["count"] == count and float(r["x"]) == float(x) and r["T"] == t
        ]
        check(len(tests) == 3, "Table S14 composition grids")
        for r in tests:
            check(
                float(gmin)
                <= float(r["Gamma_lo"])
                <= float(r["Gamma_hi"])
                <= float(gmax),
                "Thermodynamic factor",
            )
            check(
                float(dmin)
                <= float(r["drive_lo"])
                <= float(r["drive_hi"])
                <= float(dmax),
                "Driving force",
            )


def interpretation():
    """Check the three phase predictions and distinguish integral and partial heats."""
    z = 0.4
    t = 830.0
    compare(["0.47161"], [math.exp(-fusion(False, t) / (R * t))], "Saturation activity")
    compare(
        ["5.596"], [-R * (z * math.log(z) + (1 - z) * math.log(1 - z))], "Random mixing"
    )
    compare(
        ["-2.858", "-3.663"],
        [-15.2 * x * (1 - x) for x in (0.749, 0.595)],
        "Drop calorimetry",
    )
    dh = 7 * z * z * (t - 1070.51)
    ds = 7 * z * z * math.log(t / 1070.51)
    compare(
        ["-404", "-269.37", "236.55", "-32.82"],
        [7 * z * (1 - z) * (t - 1070.51), dh, -t * ds, dh - t * ds],
        "Constant excess heat capacity",
    )

    def sp(x, temp):
        h = x**2 * (-17193 - 754 * x)
        s = x**2 * (-7.627 + 4.958 * (2 * x - 1))
        return fusion(False, temp) + R * temp * math.log(1 - x) + h - temp * s

    (historical,) = [
        row
        for row in data("controls", ARCHIVE)
        if (row["panel"], row["model"], row["target"]) == ("omit", "SP", "B11")
    ]
    tl = float(historical["estimate"])
    check(abs(sp(z, tl)) < 1e-7, "Sangster and Pelton liquidus")
    left, right = z, 0.41
    for _ in range(50):
        mid = (left + right) / 2
        if sp(mid, t) > 0:
            left = mid
        else:
            right = mid
    compare(
        ["830.27", "6.98", "0.08217", "4.12"],
        [tl, sp(z, t), 100 * (1 - z / mid), tl - float(historical["obs"])],
        "Figure 5",
    )
    activities = {}
    for row in data("slope"):
        if (row["first"], row["mesh"], row["scale"], row["kind"]) != (
            "250/999",
            "200",
            "1",
            "fixed local",
        ):
            continue
        h, s, mu, gamma = map(
            float,
            (row["K_partialH"], row["K_partialS"], row["K_drive_Jmol"], row["Gamma"]),
        )
        compare(["9594.84"], [R * t * gamma * z / (1 - z)], "Crystallization curvature")
        a = (1 - z) * math.exp((h / 900 - s) / R)
        compare(["0.4770" if mu < 0 else "0.4861"], [a], "Activities at 900 K")
        activities[row["branch"]] = (float(row["K_activity"]), a)
        ideal_s = -R * math.log(1 - z)
        sat = (fusion(False, t) + h) / t - ideal_s
        compare(
            ["-0.2231", "0.0781", "4.102" if mu < 0 else "3.946"],
            [sat, abs(s - sat), s + ideal_s],
            "Partial molar entropy of KCl",
        )
        # Pure KCl fusion enthalpy from G - T(dG/dT), plus partial mixing enthalpy.
        dissolution = 4755 - 0.012734 * t**2 + 33.581 * t + 364000 / t + h
        compare(
            ["27", "54", "0.065"],
            [dissolution / t, 2 * dissolution / t, 2 * dissolution / t**2],
            "Liquidus sensitivity near 830 K",
        )
        compare(
            ["952", "-1024" if mu < 0 else "-895", "-72" if mu < 0 else "58"],
            [h + 2799.136, -t * (s + 1.378976), mu - sp(z, t)],
            "Enthalpy and entropy compensation",
        )
    compare(
        ["1.01897", "1.01897"],
        [b / a for a, b in zip(activities["low"], activities["high"], strict=True)],
        "KCl activity ratio at 830 and 900 K",
    )


def fluctuations():
    """Integrate the stored third derivatives up to the feed composition."""
    cases = json.loads((ROOT / "results/saturation_curves.json").read_text())
    (case,) = (c for c in cases if c["case"] == "original")
    grid = list(map(Fraction, case["grid"]))
    n = len(grid)
    x = Fraction(2, 5)
    check(x in grid and len(case["pair"]) == 2, "Fluctuation comparison")

    def curvature(w):
        return w[0] + sum(
            slope * float(b - a)
            for slope, a, b in zip(w[1:], grid[:-1], grid[1:], strict=True)
            if b <= x
        )

    for vector in case["pair"]:
        ideal = float(x * (1 - x))
        entropy = ideal * curvature(vector[:n])
        enthalpy = ideal * curvature(vector[n : 2 * n]) * 1000 / 900
        gamma = 1 + entropy + enthalpy
        compare(
            ["0.7472", "0.2753", "2.022516", "49.4", "0.118664"],
            [enthalpy, entropy, gamma, 100 / gamma, ideal / gamma],
            "Fluctuations at 900 K",
        )


def binaries():
    """Check Tables 4, 5, S22 and S23 directly against the thermal records."""
    panel = data("binary_liquidus")
    check(len(panel) == 101 and len({r["id"] for r in panel}) == 101, "Panel size")
    check(
        [r["id"] for r in panel if r["solid"] != r["solid_sym"]] == ["B6"],
        "Branch change",
    )
    for vals, printed in zip(data("binary_comparison"), table("binaries"), strict=True):
        check(vals["solid"] == printed[1], "Table 4 solid")
        compare(
            printed[2:],
            [float(vals[k]) for k in ("deltaS", "TL", "TL_sym", "deltaT", "linear")],
            "Table 4",
        )
        check(
            abs(float(vals["linear"]) - float(vals["deltaT"])) < 0.44,
            "First order shift",
        )
    for key, tex, output in [
        ("system", "binary-scores", "binary_comparison"),
        ("source", "binary-sources", "binary_sources"),
    ]:
        for row, cells in zip(data(output), table(tex), strict=True):
            group = [
                r
                for r in panel
                if r["system"] == row["system"] and r[key] == row["group"]
            ]
            values = [len(group)]
            errors = []
            for column in ("TL", "TL_sym"):
                err = [float(r[column]) - float(r["observed"]) for r in group]
                errors.append(err)
                values.extend(score(err))
                if key == "system":
                    values.append(sum(abs(e) < 10 for e in err))
            if key == "system":
                diffs = [
                    (a * a - b * b, abs(a - b)) for a, b in zip(*errors, strict=True)
                ]
                norm = sum(y for x, y in diffs)
                if norm:
                    values.append(abs(sum(x for x, y in diffs)) / (2 * norm))
                else:
                    check(cells.pop() == "---", "Identical curves")
            compare(cells[1 if key == "system" else 2 :], values, tex)
    for row, cells in zip(
        data("binary_eutectics"), table("binary-eutectics"), strict=True
    ):
        x0, x, t0, t, q, ds = [
            float(row[k]) for k in ("x_sym", "x", "T_sym", "T", "Q_sym", "delta_e")
        ]
        compare(cells[1:], [x0, x, t0, t, -ds * t0 * t0 / q, t - t0], "Table S23")
    heats = data("fluoride_heat")
    check(len(heats) == 25, "LiF–KF heat count")
    for t, n, passing, rms, worst in [
        (1121, 9, 8, "0.640", "1.505"),
        (1176, 7, 7, "0.025", "0.053"),
        (1360, 9, 0, "0.465", "0.677"),
    ]:
        rows = [r for r in heats if float(r["T"]) == t]
        err = []
        for r in rows:
            x = float(r["x"])
            y = 1 - x
            err.append(x * y * (-19251 - 1205 * y + 4732 * y * y) - float(r["obs"]))
        check(
            len(rows) == n
            and sum(abs(e) <= float(r["width"]) for e, r in zip(err, rows, strict=True))
            == passing,
            "Heat uncertainties",
        )
        compare([rms, worst], score([v / 1000 for v in err]), "LiF–KF enthalpies")


def printed_equilibria():
    """Use the printed fusion and mixing functions independently of tools/binaries.py."""
    si = (PAPER / "supporting.tex").read_text()
    # Conventional forms in Table S21. The coordinate is always the first salt.
    forms = {
        "LK-Cl": (
            "LiCl--KCl",
            "-17570-377x",
            "-7.627+4.958x",
            lambda x: (-17570 - 377 * x, -7.627 + 4.958 * x),
        ),
        "LK-F": (
            "LiF--KF",
            "-19251-1205(1-x)+4732(1-x)^2",
            "-1.375-3.146x",
            lambda x: (
                -19251 - 1205 * (1 - x) + 4732 * (1 - x) ** 2,
                -1.375 - 3.146 * x,
            ),
        ),
        "NC-Cl": (
            "NaCl--CsCl",
            "-4310+418x",
            "-5.764+5.901x",
            lambda x: (-4310 + 418 * x, -5.764 + 5.901 * x),
        ),
        "NC-F": ("NaF--CsF", "955+2718x", "0", lambda x: (955 + 2718 * x, 0)),
        "NR-F": (
            "NaF--RbF",
            "375",
            "-2.658+4.140(1-x)-4.702(1-x)^2",
            lambda x: (375, -2.658 + 4.140 * (1 - x) - 4.702 * (1 - x) ** 2),
        ),
    }
    pure = {}
    source = ROOT / "history/mathematical-thermodynamics/overlap36/inputs"
    raw = {r["salt"]: r for f in ("fusion", "rb_fusion") for r in data(f, source)}
    for name, h, s, _ in forms.values():
        check(f"{name} & $" + h + "$ & $" + s + "$ &" in si, "Table S21 " + name)
        for salt in name.split("--"):
            (row,) = re.findall(r"^" + salt + r"\s*&\s*(\d+[^\\]+)", si, re.M)
            pure[salt] = [float(v.replace("$", "")) for v in row.split("&")]
            check(
                pure[salt] == [float(raw[salt][k]) for k in "abcef"],
                "Tables S1/S20 " + salt,
            )
    for tab, filename in [
        ("binaries", "binary_comparison"),
        ("binary-scores", "binary_comparison"),
        ("binary-sources", "binary_sources"),
        ("binary-eutectics", "binary_eutectics"),
    ]:
        for cells, r in zip(table(tab), data(filename), strict=True):
            check(cells[0] == forms[r["system"]][0], tab + " salt order")
    for filename in ("binary_liquidus", "binary_eutectics", "binary_comparison"):
        for r in data(filename):
            name, _, _, props = forms[r["system"]]
            for suffix in ("", "_sym"):
                eut = filename == "binary_eutectics"
                x = float(r["x" + suffix] if eut else r.get("x", 0.5))
                t = float(r[("T" if eut else "TL") + suffix])
                # Tangent intercepts by complex-step differentiation of G^E.
                z = complex(x, 1.0e-20)
                h, s = props(z)
                if suffix:
                    s = (s + props(1 - z)[1]) / 2
                g = z * (1 - z) * (h - t * s)
                mu = {}
                heat = 0.0
                for salt, fraction, i in zip(
                    name.split("--"), (x, 1 - x), (1, 0), strict=True
                ):
                    a, b, c, e, f = pure[salt]
                    fus = a + b * t + c * t * t + e * t * math.log(t) + f / t
                    mu[salt] = (
                        fus
                        + R * t * math.log(fraction)
                        + g.real
                        + (i - x) * g.imag / z.imag
                    )
                    heat += fraction * (a - c * t * t - e * t + 2 * f / t)
                check(abs(max(mu.values())) < 1e-6, name + " saturation")
                if eut:
                    check(
                        abs(min(mu.values())) < 1e-6, name + " simultaneous saturation"
                    )
                    check(
                        abs(heat + x * (1 - x) * h.real - float(r["Q" + suffix]))
                        < 1e-6,
                        name + " heat of fusion",
                    )
                else:
                    expected = (
                        r["solid" + suffix]
                        if filename == "binary_liquidus"
                        else r["solid"]
                    )
                    check(max(mu, key=mu.get) == expected, name + " primary crystal")
    print(
        "Checked 202 liquidus states, 10 equimolar states and 10 eutectics from the SI functions."
    )


def citations():
    """Keep the SI's article reference numbers synchronized with the bibliography."""
    article = (PAPER / "manuscript.tex").read_text()
    supplement = (PAPER / "supporting.tex").read_text()
    bib = re.findall(r"\\bibitem\{(\w+)\}", article)
    cites = re.findall(r"\\cite\{([^}]+)\}", article)
    order = list(dict.fromkeys(key for group in cites for key in group.split(",")))
    check(order == bib, "Article references must follow order of first citation")
    refs = re.findall(r"Refs?\.~(\d+)(?:--(\d+))?", supplement)
    keys = [bib[int(n) - 1] for group in refs for n in group if n]
    check(
        keys
        == "sp basin sp basin drop drop janaf mal ghosh sp behl thulin licht drop janaf drop powers nbs korin parker drop sp bhatia sp sp lipkina thoma capelli hong".split(),
        "SI reference order or article numbers changed",
    )


def documents():
    title = (ROOT / "README.md").read_text().splitlines()[0].removeprefix("# ")
    check((PAPER / "README.md").read_text().startswith("# " + title + "\n"), "paper title")
    check(f'  title: "{title}"' in (ROOT / "CITATION.cff").read_text(), "citation title")
    for stem, tables, figures in (("manuscript", 5, 6), ("supporting", 23, 5)):
        pdf = PAPER / (stem + ".pdf")
        text = subprocess.check_output(["pdftotext", "-layout", pdf, "-"], text=True)
        check("??" not in text and "�" not in text, stem + " unresolved text")
        check(title in " ".join(text[:300].split()), stem + " title")
        check("Qing Shao" in text[:500] and "University of Kentucky" in text[:500], stem + " author")
        check("7df7389" in text, stem + " calculation revision")
        for value in ("0.34", "7.47", "37.13"):
            check(value in text, stem + " missing cross-system result " + value)
        heading = "Appendix A. Nomenclature" if stem == "supporting" else "Notation"
        check(heading in text.splitlines(), stem + " notation heading")
        for label in ("Roman symbols", "Greek symbols", "Subscripts, superscripts and operators"):
            check(label in text.splitlines(), stem + " missing " + label)
        if stem == "supporting":
            check("S8–S9. Phase amounts, heat balances and reported units" in text, "appendix end")
        prefix = "S" if stem == "supporting" else ""
        for label, n in (("Table", tables), ("Figure", figures)):
            numbers = re.findall(rf"\b{label} {prefix}(\d+):", text)
            check(
                list(map(int, numbers)) == list(range(1, n + 1)),
                stem + " " + label + " captions",
            )
        for value in (
            "827.61",
            "832.40",
            "129.66",
            "279.64",
            "4.79",
            "0.217",
            "830.2",
            "0.082",
            "269.37",
            "236.55",
        ):
            check(value in text, stem + " missing " + value)


if __name__ == "__main__":
    observations = saturation()
    deviations(observations)
    widths()
    phase_pairs()
    equilibrium_compositions()
    transfer_margins()
    calorimetry()
    references()
    interpretation()
    fluctuations()
    printed_equilibria()
    binaries()
    citations()
    documents()
    print("Article and SI checks passed.")

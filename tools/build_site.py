"""Build an offline research page from Figures 2 and 6 and the five phase diagrams."""

import argparse
import csv
import json
from pathlib import Path

from scipy.optimize import brentq
from saltbounds.data import observations, require
from saltbounds.properties import Family
from saltbounds.scenarios import Example, gas

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"


def series():
    obs = observations()
    z, observed = map(float, obs.pop("B11"))
    require(z == 0.4 and observed == 826.15, "withheld point")
    family = Family("shared", mesh=200, train=obs, probe=".5824")
    cases = json.loads((RESULTS / "slope_pairs.json").read_text())
    (pair,) = (
        case
        for case in cases
        if case["mesh"] == 200
        and case["local"]
        and case["first"] is None
        and case["scale"] == 1
    )
    require(list(map(str, family.grid)) == pair["grid"], "Figure 2 grid")
    with (RESULTS / "saturation.csv").open() as file:
        rows = [r for r in csv.DictReader(file) if r["case"] == "original"]
    output = []
    for v, row in zip(pair["pair"], rows, strict=True):
        model = Example(family, v)
        tl = model.liquidus(z)
        require(abs(tl - float(row["TL"])) < 1e-7, "liquidus")
        values = []
        for i in range(8220, 8381):
            t = i / 10
            mu = gas * t * model.drive(z, t)[0]
            solid = 0.0
            if mu > 0:
                x = brentq(lambda u: model.drive(u, t)[0], z, 0.48)
                solid = 100 * (1 - z / x)
            require(model.drive(z / (1 - solid / 100), t)[1] < 0, "LiCl stability")
            require((mu > 0) == (t < tl), "phase")
            if values:
                require(mu < values[-1][0] and solid <= values[-1][1] + 1e-7, "trend")
            if i == 8300:
                require(abs(mu - float(row["mu"])) < 1e-6, "driving force")
                require(abs(solid - float(row["solid_pct"])) < 1e-6, "KCl balance")
            values.append([round(float(mu), 6), round(float(solid), 7)])
        output.append({"tl": round(tl, 6), "values": values})
    return output


def diagrams():
    """Recompute the curves and cross-check every marker against Tables 4, 5 and S23."""
    from binaries import SALTS, X, fields, solve, eutectic, read
    from math import isclose, sqrt

    panel = read(RESULTS / "binary_liquidus.csv")
    summary = {r["system"]: r for r in read(RESULTS / "binary_comparison.csv")}
    euts = {r["system"]: r for r in read(RESULTS / "binary_eutectics.csv")}
    output = []
    require(
        len(panel) == 101 and set(summary) == set(euts) == set(SALTS), "five systems"
    )
    for key, salts in SALTS.items():
        h, s = fields(key)
        scores, eu = summary[key], euts[key]
        sample = [r for r in panel if r["system"] == key]
        require(len(sample) == int(scores["n"]), "reading count")
        curves = []
        for suffix, entropy in [("", s), ("_sym", (s + s(1 - X)) / 2)]:
            xe, te, _ = eutectic(key, h, entropy)
            tl, solid, _ = solve(key, 0.5, h, entropy)
            for col, value in [("x", xe), ("T", te), ("TL", tl)]:
                target = (scores if col == "TL" else eu)[col + suffix]
                require(isclose(value, float(target), abs_tol=1e-8), key + col)
            require(solid == scores["solid"], "equimolar crystal")
            errors = []
            for row in sample:
                t, phase, _ = solve(key, float(row["x"]), h, entropy)
                require(abs(t - float(row["TL" + suffix])) < 1e-6, "temperature")
                require(phase == row["solid" + suffix], "terminal crystal")
                errors.append(t - float(row["observed"]))
            rms = sqrt(sum(e * e for e in errors) / len(errors))
            worst = max(map(abs, errors))
            count = sum(abs(e) < 10 for e in errors)
            for col, value in [("rms", rms), ("worst", worst), ("below10", count)]:
                require(isclose(value, float(scores[col + suffix]), abs_tol=1e-7), col)
            points = []
            for x in sorted({i / 200 for i in range(2, 199)} | {xe}):
                t, _, _ = solve(key, x, h, entropy)
                require(t >= te - 1e-6, "eutectic minimum")
                if points:
                    require((t < points[-1][1]) == (x <= xe), "liquidus slope")
                points.append([x, t])
            curves.append(
                dict(
                    x=round(xe, 8),
                    t=round(te, 6),
                    tl=round(tl, 6),
                    rms=round(rms, 6),
                    worst=round(worst, 6),
                    count=count,
                    line=[[round(x, 8), round(t, 5)] for x, t in points],
                )
            )
        obs = [
            [
                round(float(r["x"]), 7),
                round(float(r["observed"]), 4),
                float(r["width"] or 0),
            ]
            for r in sample
        ]
        output.append(dict(key=key, salts=salts, solid=solid, curves=curves, obs=obs))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    page = ROOT / "site/index.html"
    template = (ROOT / "site/template.html").read_text()
    title = (ROOT / "paper/README.md").read_text().splitlines()[0].removeprefix("# ")
    require(f"<h2>{title}</h2>" in template, "webpage manuscript title")
    require(template.count("/*DATA*/") == 1, "missing data placeholder")
    html = template.replace("/*DATA*/", json.dumps(series(), separators=(",", ":")))
    require(template.count("/*MELTS*/") == 1, "missing phase diagrams")
    html = html.replace(
        "/*MELTS*/", json.dumps(diagrams(), separators=(",", ":"), allow_nan=False)
    )
    if args.check:
        require(page.read_text() == html, "rebuild with python tools/build_site.py")
    else:
        page.write_text(html)
    print("Verified ten liquidus curves, 101 readings and 322 LiCl–KCl states.")

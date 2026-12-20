"""Build an offline research page using the two liquid functions in Figure 2."""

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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    page = ROOT / "site/index.html"
    template = (ROOT / "site/template.html").read_text()
    require(template.count("/*DATA*/") == 1, "missing data placeholder")
    html = template.replace("/*DATA*/", json.dumps(series(), separators=(",", ":")))
    if args.check:
        require(page.read_text() == html, "rebuild with python tools/build_site.py")
    else:
        page.write_text(html)
    print("Verified two liquidus temperatures and 322 equilibrium states.")

"""Rebuild joint phase tests, transfer sensitivity and signed heat-capacity examples."""

import json
import numpy as np
from revision import dest, save
from saltbounds import thermal_path as tp
from saltbounds.decisions import calibration, paired, design, contraction, interval
from saltbounds.properties import Family, intersection, events
from saltbounds.data import require, observations
from saltbounds.scenarios import Example
from saltbounds.fusion_tests import latent_bounds, heating_path, loading_sensitivity


def read_curve(r):
    width = r["event_width"]
    f = Family(
        r["mode"],
        r["L"],
        200,
        r["shift"],
        onset=intersection(width) if width else None,
        probe=r["probe"],
    )
    require(list(map(str, f.grid)) == r["grid"], "grid")
    return Example(f, r["values"])


def paths(records):
    rows = []
    fixed = []
    for r in records:
        if (
            r["mode"] == "fixed"
            and r["x"] == 0.725
            and r["event_width"] is None
            and not r["shift"]
        ):
            e = read_curve(r)
            g = e.grid
            fixed.append(np.r_[e.k[0], (34386 + 2262 * g) / (1000 * tp.R), 0, 0])
    require(len(fixed) == 2, "fixed endpoints")
    vectors = []

    def add(name, c, grid, v, fixed_heat=False):
        metrics = tp.verified(v, c, grid, fixed=fixed_heat)
        if fixed_heat:
            for key in ("max_drop_ratio", "refK", "refLi"):
                metrics[key] = None
        rows.append(dict(name=name, c=c, **metrics))
        vectors.append(dict(name=name, c=c, grid=grid.tolist(), values=v.tolist()))
        return metrics

    for c in [-7, 0, 7]:
        trial = add("variable", c, tp.grid, tp.solve(c))
    target = trial["aHot"]
    a, b = [tp.verified(v, 0, g, fixed=True)["aHot"] for v in fixed]
    weight = np.log(target / a) / np.log(b / a)
    require(0 < weight < 1, "overlap")
    mix = add("fixed", 0, g, (1 - weight) * fixed[0] + weight * fixed[1], True)
    require(abs(mix["aHot"] - target) < 1e-10, "activity witness")
    for sign, v in zip(["low", "high"], fixed):
        add("fixed_" + sign, 0, g, v, True)
    for c in [-3, 0, 7]:
        both = add("both", c, tp.grid, tp.solve(c, on=True))
        require(both["earlier"] < 2, "early fit")
    save("thermal_paths", rows)
    (dest / "thermal_curves.json").write_text(json.dumps(vectors, indent=1) + "\n")


def diagnostics(records):
    latent = []
    early = []
    active = []
    for r in records:
        if r["x"] != 0.582 or r["shift"]:
            continue
        if (
            r["event_width"] == 2.3
            and r["mode"] in ("fixed", "printed")
            and r["direction"] == -1
        ):
            e = read_curve(r)
            keep = [k for k in events() if k != "B14"]
            row = e.check(keep)
            require(
                row["early_max"] < 2 and abs(row["te"] - float(events()["B14"])) > 2,
                "B14 test",
            )
            early.append(dict(mode=r["mode"], **row))
        if r["mode"] == "shared" and r["event_width"] == 2:
            e = read_curve(r)
            for z in [None, 0.587, 0.59]:
                latent.append(dict(sign=r["direction"], **heating_path(e, z)))
            check = e.check()
            for k, (x, t) in observations().items():
                active.append(
                    dict(
                        sign=r["direction"],
                        id=k,
                        final_error=e.liquidus(float(x)) - float(t),
                        earlier_error=check["te"] - float(events()[k]),
                    )
                )
    require(len(latent) == 6 and len(early) == 2, "missing examples")
    save("latent", latent)
    save("event_residuals", active)
    save("B14", early)
    save("latent_bounds", [latent_bounds()])
    save("capsule", [loading_sensitivity()])
    print(
        "B14 sensitivity",
        list(map(float, interval([k for k in events() if k != "B14"]))),
    )


def run():
    records = json.loads((dest / "curves.json").read_text())
    paths(records)
    diagnostics(records)
    save("calibration", [row for mesh in [100, 200, 400] for row in calibration(mesh)])
    save("joint_design", design())
    models = []
    curves = []
    for kind in ["calibration", "B11", "set1"]:
        for result, e in paired(kind):
            models.append(result)
            curves.append(
                dict(
                    case=kind,
                    sign=result["sign"],
                    train=list(e.f.points),
                    grid=list(map(str, e.f.grid)),
                    values=e.v.tolist(),
                )
            )
    save("pairs", models)
    (dest / "pair_curves.json").write_text(json.dumps(curves, indent=1) + "\n")
    settings = [
        (1, (".5822", ".5832")),
        (0.9975, (".5822", ".5832")),
        (0.995, (".5822", ".5832")),
        (0.99, (".58230", ".58310")),
        (0.985, (".58231", ".58306")),
        (0.98, (".582334", ".583008")),
        (0.975, (".582351", ".582951")),
    ]
    results = [
        contraction(first, scale, bracket)
        for first in [None, ".251"]
        for scale, bracket in settings
    ]
    save("contraction", results)
    print(
        "Checked shared references, fusion, heat capacity, joint design and common width sensitivity."
    )


if __name__ == "__main__":
    run()

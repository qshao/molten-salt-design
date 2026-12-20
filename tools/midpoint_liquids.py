"""Construct one stable liquid close to each of the two sets of seven forecasts."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from saltbounds.data import observations, require
from saltbounds.decisions import interval, set1
from saltbounds.properties import Family
from saltbounds.scenarios import Example
from saltbounds.thermo import D

out = Path("results")
historical = Path("history/research-cycles/frontiers/results/forecast")


def construct(mode):
    fixed = mode == "fixed"
    source = historical / "design_predict24.csv" if fixed else out / "joint_design.csv"
    with source.open() as fp:
        targets = {
            r["target" if fixed else "key"]: (
                D(r["x"]),
                D(r["forecast" if fixed else "mid"]),
            )
            for r in csv.DictReader(fp)
        }
    data = observations()
    train = {k: data[k] for k in set1}
    require(set(targets) == data.keys() - train.keys(), "withheld IDs")
    f = Family(
        mode,
        mesh=200,
        train=train,
        onset=None if fixed else interval(train),
        probe=".5824",
    )
    kw = f.constraints(stable=True)
    rows = []
    bounds = []
    for x, t in targets.values():
        # A sufficient split at the trial eutectic. No withheld phase labels
        # or readings enter this construction.
        for i, sign in [(0, 1), (1, 1), (int(x > D(".5824")), -1)]:
            d = f.dr(x, i, t + sign * D(".099"))
            rows.append(sign * f.vector(d))
            bounds.append(-sign * float(d.const.mid))
    kw["A_ub"] = np.vstack((kw["A_ub"], rows))
    kw["b_ub"] = np.r_[kw["b_ub"], bounds]
    res = linprog(np.zeros(f.size), **kw)
    require(res.success, res.message)
    liquid = Example(f, res.x)
    stats = liquid.check(train)
    require(fixed or stats["early_max"] < 2, "earlier readings")
    for x, t in targets.values():
        require(abs(liquid.liquidus(float(x)) - float(t)) < 0.1, "forecast")
    return dict(mode=mode, grid=list(map(str, f.grid)), values=res.x.tolist())


if __name__ == "__main__":
    curves = [construct(name) for name in ("fixed", "shared")]
    (out / "midpoint_curves.json").write_text(json.dumps(curves, indent=1) + "\n")

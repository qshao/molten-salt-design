"""Generate the phase comparisons, activity response and arrest sensitivities."""

import json
import numpy as np
from scipy.optimize import linprog
from revision import dest, save
from saltbounds.decisions import paired, interval
from saltbounds.slope import shared_heat, local_bounds, describe
from saltbounds.scenarios import Example
from saltbounds.data import observations, require
from saltbounds.properties import Family


def arrest(results):
    for name, w in [("all", 2), ("wider", 2.3), ("omit B14", 2), ("final only", None)]:
        keep = [k for k in observations() if name != "omit B14" or k != "B14"]
        f = Family(
            "shared", mesh=200, onset=interval(keep, w) if w else None, probe=".5824"
        )
        kw = f.constraints(True)
        obj = -f.vector(f.molar(".582"))
        eq = np.c_[np.eye(f.size)[-2:], -np.eye(f.size)[-2:]]
        r = linprog(
            np.r_[obj, -obj],
            A_ub=np.kron(np.eye(2), kw["A_ub"]),
            b_ub=np.tile(kw["b_ub"], 2),
            A_eq=eq,
            b_eq=[0, 0],
            bounds=kw["bounds"] * 2,
            options=kw["options"],
        )
        require(r.success, r.message)
        first, second = r.x.reshape(2, -1)
        require(np.max(np.abs(first[-2:] - second[-2:])) < 1e-9, "reference mismatch")
        second[-2:] = first[-2:]
        for v in (first, second):
            row = Example(f, v).check(keep)
            if w:
                require(row["early_max"] < w, "arrest")
            results.append(dict(case=name, gap_Jmol=-r.fun, **row))


def main():
    rows = []
    pairs = []
    outer = []
    for mesh in (100, 200, 400):
        for count in (13, 14):
            outer.extend(local_bounds(count, mesh))
        cases = [(z, None) for z in (1, 0.99, 0.975)]
        if mesh == 200:
            cases.append((1, ".251"))
        for z, first in cases:
            for local in (False, True):
                result, curves = shared_heat(z, mesh, first, local)
                rows.extend(result)
                pairs.append(curves)
    save("slope", rows)
    save("factor", outer)
    (dest / "slope_pairs.json").write_text(json.dumps(pairs, indent=1) + "\n")
    settings = []
    arrest(settings)
    save("arrest_effect", settings)
    examples = []
    for first in [None, ".251"]:
        for _, e in paired("B11", first_x=first):
            examples.append(dict(first=first or "250/999", **describe(e.v, e.f)))
    save("variable_heat", examples)


if __name__ == "__main__":
    main()

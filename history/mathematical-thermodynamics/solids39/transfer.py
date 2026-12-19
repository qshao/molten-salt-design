"""Propagate the solid term to every observation containing both KF and RbF."""

import csv
import numpy as np
from equilibrium import DATA, IDS, OUT, save, highT, onset, fmt
from audit39 import score


def run():
    with (OUT / "floor.csv").open() as f:
        ref = {int(r["id"]): float(r["error"]) for r in csv.DictReader(f)}
    tests = []
    points = []
    for law, W in [("original", 2500.0), ("collective", "collective")]:
        err = ref.copy()
        lower = {}
        for i in IDS:
            q = DATA[i]
            if q.a != "F" or not {"K", "R"} <= set(q.s):
                continue
            hi, phase = highT(q.s, q.a, np.array(q.x), W)
            err[i] = hi - q.t
            if law == "original":
                assert abs(ref[i] - err[i]) < 1e-6
            points.append(
                dict(
                    model=law,
                    id=i,
                    s=q.s,
                    obs=q.t,
                    liquidus=hi,
                    error=err[i],
                    phase=phase,
                )
            )
        for i in [517, 522, 523, 524]:
            q = DATA[i]
            lo, x, p, tol = onset(i, W)
            lower[i] = lo - q.t
            for r in points:
                if r["model"] == law and r["id"] == i:
                    r.update(solidus=lo, err_lo=lower[i], incipient=fmt(x))
        groups = {
            "all": IDS,
            "affected": [q["id"] for q in points if q["model"] == law],
            "three": [522, 523, 524],
        }
        for group, ids in groups.items():
            tests.append(dict(model=law, **score(group, [err[i] for i in ids])))
        tests.append(
            dict(
                model=law, **score("three_solidus", [lower[i] for i in groups["three"]])
            )
        )
        tests.append(dict(model=law, **score("other_LKR_solidus", [lower[517]])))
    for r in points:
        for k in ["solidus", "err_lo", "incipient"]:
            r.setdefault(k, "")
    save("transfer", points)
    save("combined", tests)


if __name__ == "__main__":
    run()

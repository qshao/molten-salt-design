"""Necessary pairwise bounds for monotone terminal liquidus branches.

Use nominal coordinates and report separate sensitivity to rounding. The
phase-marker sets are literature compilations with unknown scatter.
"""

from itertools import combinations
import numpy as np
from base27 import save, read
from transfer_tests import experiments
from independent_cs import U, X, CLEAN


def main():
    rows = []
    overlap = []
    leader = []
    for j in (3, 4):
        x, t, label, sets = experiments(j)
        assert np.all((x <= 0.36) | (x >= 0.49))
        side = x > 0.49
        for i, k in combinations(np.argsort(x), 2):
            if side[i] != side[k]:
                continue
            # Positive when slopes point in the thermodynamically normal direction
            dx = x[k] - x[i]
            dt = (t[k] - t[i]) * (1 if side[i] else -1)
            info = [
                j,
                "Li" if side[i] else "partner",
                i + 1,
                k + 1,
                label[i],
                label[k],
                x[i],
                x[k],
                t[i],
                t[k],
                dx,
                dt,
            ]
            # Keep all exact-order violations, plus pairs separated by <1 mol percent.
            if dt < 0 or dx < 0.01:
                rows.append([*info, max(-dt / 2, 0), dt / dx])
            for ux in (0.0, 0.0005, 0.002):
                for low, high in [(0, np.inf), (0, 2000), (100, 2000), (250, 2000)]:
                    # Each point may shift in x by ux in either direction.
                    # For nominal ordering with optional swaps use the full envelope.
                    width = dx - 2 * ux
                    a = width * (low if width >= 0 else high)
                    b = (dx + 2 * ux) * high
                    gap = max(a - dt, dt - b, 0)
                    if gap > 0:
                        overlap.append([*info, ux, low, high, gap / 2])
    save(
        "phase_conflict",
        "j branch i k label_i label_k x_i x_k T_i T_k dx directed_dT min_max implied_slope",
        rows,
    )
    save(
        "phase_tolerances",
        "j branch i k label_i label_k x_i x_k T_i T_k dx directed_dT ux min_slope max_slope min_max",
        overlap,
    )
    records = read("imbalance_detail")
    table = read("imbalance_shape")
    for r in table:
        if r["j"] != "4" or float(r["min_rel"]) <= 0 or int(r["failures"]) != 0:
            continue
        key, rule = r["key"], r["rule"]
        old = next(
            x for x in table if x["j"] == "3" and x["key"] == key and x["rule"] == rule
        )
        if float(old["min_rel"]) <= 0 or int(old["failures"]) != 0:
            continue

        def errors(j):
            return np.array(
                [
                    float(v["delta"])
                    for v in records
                    if v["j"] == str(j) and v["key"] == key and v["rule"] == rule
                ]
            )

        rb, cs = errors(3), errors(4)
        hist, new = cs[: -len(X)], cs[-len(X) :]
        sets = [rb, hist, new]
        summary = [
            [
                np.mean(d**2) ** 0.5,
                max(abs(d)),
                np.sort(abs(d))[-3:].mean(),
                sum(abs(d) > 15),
            ]
            for d in sets
        ]
        a = np.array(summary)
        leader.append(
            [
                key,
                rule,
                *a.mean(axis=0),
                *a.max(axis=0),
                max(abs(new / U)),
                max(abs((new / U)[CLEAN])),
                *a[:, :2].ravel(),
            ]
        )
    save(
        "phase_balance",
        "key rule mean_rms mean_max mean_top3 mean_over15 worst_rms worst_max worst_top3 worst_over15 OTU_scaled OTU_clean_scaled Rb_rms Rb_max Cs_rms Cs_max OTU_rms OTU_max",
        leader,
    )


if __name__ == "__main__":
    main()

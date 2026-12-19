"""Bound how much a correction can change both thermal edge drives."""

from response import *
from scipy.optimize import brentq


def solve():
    rows = []
    for name, m in ps.controls().items():
        for i, j in PAIRS:
            x, y = [np.array(DATA[k].x) for k in (i, j)]
            span = (DATA[j].t - DATA[i].t) / 2 - 1e-6

            def gap(e):
                return min(
                    r["gap"]
                    for r in contrast(name, m, i, j, x, y, DATA[i].t + e, DATA[j].t - e)
                )

            grid = np.linspace(0, span, 61)
            g = np.array([gap(h) for h in grid])
            floor = 0 if g[0] <= 0 else brentq(gap, 0, span)
            rows.append(
                dict(
                    model=name,
                    i=i,
                    j=j,
                    min_gap_10=gap(10),
                    minimum_equal_signed_change=max(0, gap(10)) / 2,
                    nominal_crossing_K=floor,
                    max_step=np.diff(g).max(),
                )
            )
    save(OUT / "threshold.csv", rows)


if __name__ == "__main__":
    solve()

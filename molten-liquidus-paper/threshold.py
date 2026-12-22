"""Sensitivity of the required sign changes to the reference and the data."""

from analysis import OUT
from bounds import window
from scipy.optimize import brentq
import pandas as pd
import numpy as np


def run():
    d = pd.read_csv(OUT / "states.csv", dtype={"id": str}).set_index("id")
    rows = []
    for label, indices, dx in [
        ("main", ["57", "68", "55"], 0),
        ("shift 0.002", ["57", "68", "55"], 0.002),
        ("shift 0.005", ["57", "68", "55"], 0.005),
        ("redrawn", ["57", "79", "55"], 0),
    ]:
        q = d.loc[indices]
        x = q.x.values + np.array([1, -1, 1]) * dx
        obs = q.observed.to_numpy()
        for strain in [True, False]:

            def v(t):
                return np.array(
                    [
                        window("NC-F", 0, u, T + sg * t, strain)
                        for u, T, sg in zip(x, obs, [-1, 1, -1])
                    ]
                )

            def margins(t):
                a, b, c = v(t)
                return np.array([a, a - b, c - b, c])

            t = 23.48
            e = margins(t)
            lim = [
                brentq(lambda h: margins(h)[i], 0, 75)
                if e[i] > 0 or margins(0)[i] > 0
                else 0
                for i in range(4)
            ]
            rows.append(
                dict(
                    scenario=label,
                    strain=strain,
                    x1=x[0],
                    x2=x[1],
                    x3=x[2],
                    lo1=v(t)[0],
                    hi2=v(t)[1],
                    lo3=v(t)[2],
                    up1=e[0],
                    down1=e[1],
                    up2=e[2],
                    down2=e[3],
                    threshold=min(lim),
                    active=np.argmin(lim) + 1,
                )
            )
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "threshold.csv", index=False)
    print(s.round(6).to_string(index=False))


if __name__ == "__main__":
    run()

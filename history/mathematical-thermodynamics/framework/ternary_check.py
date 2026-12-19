"""Numerical composition Hessians for each ternary alternative at central parameters."""

import numpy as np
from sharing import CASES, FLINAK, PAIRS, R, ternary, output, HERE


def check(x, t, case, system):
    # Directional derivatives at fixed sum and centered step in each independent fraction.
    def grad(y):
        mu = ternary(y, t, case, system)[3]
        return mu[:2] - mu[2]

    ideal = R * t * (np.diag(1 / x[:2]) + 1 / x[2])
    mats = []
    for step in [2.0e-5, 1.0e-5]:
        dirs = step * np.array([[1, 0, -1], [0, 1, -1]])
        mats.append(
            ideal + np.stack([(grad(x + d) - grad(x - d)) / (2 * step) for d in dirs], axis=1)
        )
    mat = mats[-1]
    return [
        min(np.linalg.eigvalsh((mat + mat.T) / 2)),
        abs(mat[0, 1] - mat[1, 0]),
        np.max(abs(mat - mats[0])),
    ]


def run():
    rows = []
    for name, system in (("full", FLINAK), ("pairs", PAIRS)):
        suffix = "" if name == "full" else "_pairs"
        for case in CASES:
            states = []
            for key, field in (("coexistence", "T_K"), ("ternary", "calculated_K")):
                table = np.genfromtxt(
                    HERE / "results" / (key + suffix + ".csv"),
                    names=True,
                    dtype=None,
                    encoding="utf8",
                    delimiter=",",
                )
                for r in table[table["case"] == case]:
                    x = np.array([r["xLi"], r["xNa"], r["xK"]])
                    states.append((x, r[field]))
            nodes = [
                (np.array([i, j, 20 - i - j]) / 20, t)
                for i in range(1, 19)
                for j in range(1, 20 - i)
                for t in (732.9, 775.0, 825.0, 900.0, 1000.0, 1100.0, 1200.0, 1360.0)
            ]
            for subset, samples in (("roots", states), ("grid", nodes)):
                m = np.array([check(x, t, case, system) for x, t in samples])
                index = np.argmin(m[:, 0])
                x, t = samples[index]
                rows.append(
                    [name, case, subset, len(samples), m[index, 0], *x, t, *m.max(axis=0)[1:]]
                )
    output(
        "ternary_stability",
        "model case sample n min_eigen xLi xNa xK T asymmetry step_change",
        rows,
    )
    print("Minimum sampled eigenvalue", min(r[4] for r in rows))
    assert all(r[4] > 0 and max(r[-2:]) < 0.1 for r in rows)


if __name__ == "__main__":
    run()

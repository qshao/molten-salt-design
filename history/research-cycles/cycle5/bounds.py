"""Necessary hot constraints using fixed solid trial compositions. No model fitting."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "cycle4"))
from lab import DATA, np, Model, CORE, Law, ps, save
from scipy.optimize import linprog


def bounds():
    rows = []
    mix = []
    for i in [524, 523, 517, 751]:
        q = DATA[i]
        s, a = q.s, q.a
        x = np.array(q.x)
        T = q.t + 10

        def mu(law):
            return law(s, a, x, T)

        iso = (mu(CORE) - mu(Law("isoH"))) / 8.7
        direction = (mu(CORE) - mu(Law("smallH"))) / 8.7 - iso
        for tag, m in [("core", CORE), ("study38", Model())]:
            for solid in [2500, "collective"]:
                trials = ps.states(s, a, mu(m), T, solid)
                keys = list(trials)
                D, Y = zip(*trials.values())
                D = np.array(D)
                Y = np.array(Y)
                for b in [-1, 0, 1]:
                    slope = Y @ (iso + b * direction)
                    lo, j = max(
                        [(-v / r, k) for k, v, r in zip(keys, D, slope) if r < -1e-9],
                        default=(-np.inf, "-"),
                    )
                    hi, k = min(
                        [(-v / r, k) for k, v, r in zip(keys, D, slope) if r > 1e-9],
                        default=(np.inf, "-"),
                    )
                    rows.append(
                        dict(
                            id=i,
                            base=tag,
                            solid=solid,
                            b=b,
                            low_kJmol=lo,
                            lower_phase=j,
                            high_kJmol=hi,
                            upper_phase=k,
                            excluded=int(
                                lo >= hi or any((abs(slope) < 1e-9) & (D >= 0))
                            ),
                        )
                    )
                M = np.column_stack([Y @ iso, Y @ direction])
                # Any convex combination of trial drives lower-bounds their maximum.
                for mode in ["linear", "all4"]:
                    if mode == "all4":
                        # Independent center-site multiplicity x_j on the same triple.
                        p = x.prod()
                        w = p / x * x[1] + np.array([0, p, 0])
                        w += p * x[1] - x @ w
                        M = np.column_stack([M, Y @ w * 1000])
                    z = linprog(
                        -D,
                        A_eq=np.vstack([M.T, np.ones(len(D))]),
                        b_eq=[0] * M.shape[1] + [1],
                        method="highs",
                    )
                    if z.success:
                        assert max(abs(M.T @ z.x)) < 1e-7
                    mix.append(
                        dict(
                            id=i,
                            base=tag,
                            solid=solid,
                            basis=mode,
                            bound_Jmol=-z.fun if z.success else "",
                            weights=" ".join(
                                f"{k}={v:.12g}" for k, v in zip(keys, z.x) if v > 0
                            )
                            if z.success
                            else "",
                            excluded=int(z.success and -z.fun >= 0),
                        )
                    )
    save(HERE / "results/hot.csv", rows)
    save(HERE / "results/dual.csv", mix)


if __name__ == "__main__":
    bounds()

from tree import OUT, library, ps, run, save, np, IDS, DATA, all_metrics
from folds import errors
from scipy.optimize import brentq
import sys


def shortlist():
    _, models, _ = library()
    return {
        **ps.controls(),
        **{
            k: models[k]
            for k in [
                "none",
                "net_b4_none",
                "net_b4_m10",
                "edit_b4_b4",
                "edit_b4_shell",
                "edit_b5_shell",
                "edit_a21_shell",
            ]
        },
    }


def alternative(models):
    rows = []
    metrics = []
    folds = {}
    e = errors(OUT)
    for tag, m in models.items():
        for i in IDS:
            q = DATA[i]
            x = np.array(q.x)

            def f(T):
                return max(
                    (d, k)
                    for k, (d, y) in ps.states(
                        q.s, q.a, m(q.s, q.a, x, T), T, "collective"
                    ).items()
                )

            if "K" in q.s and "R" in q.s:
                t = brentq(lambda t: f(t)[0], 450.0, 1550.0)
            else:
                t = q.t + e[tag][i]
            rows.append(
                dict(
                    model=tag,
                    id=i,
                    system=q.s + "-" + q.a,
                    error_K=t - q.t,
                    delta=t - q.t - e[tag][i],
                )
            )
            folds.setdefault(tag, {})[i] = t - q.t
        metrics.append(all_metrics(folds[tag], tag, "collective", folds["study38"]))
    save(OUT / "collective.csv", rows)
    save(OUT / "solid_scores.csv", metrics)


if __name__ == "__main__":
    ms = shortlist()
    run(ms, OUT)
    if len(sys.argv) == 1:
        alternative(ms)

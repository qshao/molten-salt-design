"""Source omission and explicit composition shifts for the marker inequalities."""

from bounds import minimum, window
from analysis import OUT, LIQUIDS, solve
import numpy as np
import pandas as pd


def run():
    d = pd.read_csv(OUT / "states.csv", dtype={"id": str})
    cases = []
    tests = []
    for k, t, ids in [("NR-F", 10, ["O6"]), ("NC-F", 23.48, ["57", "68", "55"])]:
        a = d[d.system == k]
        c = LIQUIDS[k]["x_e"]
        for src in [
            "all",
            *a.source.unique(),
            "no ORNL",
            "no O6",
            "no Deadmore or replot",
        ]:
            if src == "all":
                b = a
            elif src == "no ORNL":
                b = a[~a.source.str.startswith("ORNL")]
            elif src == "no O6":
                b = a[a.id != "O6"]
            elif src == "no Deadmore or replot":
                b = a[~a.source.isin(["SP_ref49", "Deadmore"])]
            else:
                b = a[a.source != src]
            if len(a) == len(b) and src != "all":
                continue
            M, _ = minimum(k, 0, b, t)
            cases.append(
                dict(
                    system=k,
                    removed=src,
                    n=len(b),
                    lower=M,
                    tol=t,
                    baseline_rms=np.sqrt(np.mean((b.strain - b.observed) ** 2)),
                    rms=np.sqrt(np.mean((b["T"] - b.observed) ** 2)),
                    max0=max(abs(b.strain - b.observed)),
                    worst=max(abs(b["T"] - b.observed)),
                )
            )
        for dx in [0, 0.002, 0.005]:
            prev_x = c
            prev = 0.0
            for ident in ids:
                q = a[a.id == ident].iloc[0]
                sign = -1 if ident == "68" else 1
                x = q.x + sign * dx
                v = window(k, 0, x, q.observed - sign * t)
                assert prev_x < x and v * sign > 0
                # Consecutive endpoint bounds give a signed constraint on the interval mean.
                tests.append(
                    dict(
                        system=k,
                        tol=t,
                        dx=dx,
                        id=ident,
                        x=x,
                        limit=v,
                        mean_delta=(v - prev) / np.log(x / prev_x),
                    )
                )
                prev_x = x
                prev = v
    for name, v in [("omissions", cases), ("constraints", tests)]:
        z = pd.DataFrame(v)
        z.to_csv(OUT / (name + ".csv"), index=False)
        print(z.round(6).to_string(index=False))
    adverse = []
    for dx in [0, 0.002]:

        def error(r):
            c = LIQUIDS[r.system]["x_e"]
            lo, hi = r.x - dx, r.x + dx
            xs = [lo, hi] + ([c] if lo <= c <= hi else [])
            return max(abs(solve(r.system, x)["T"] - r.observed) for x in xs)

        e = np.array([error(r) for r in d.itertuples()])
        adverse.append(
            dict(dx=dx, rms=np.mean(e**2) ** 0.5, worst=e.max(), hits=sum(e < 10))
        )
    pd.DataFrame(adverse).to_csv(OUT / "archive_shifts.csv", index=False)


if __name__ == "__main__":
    run()

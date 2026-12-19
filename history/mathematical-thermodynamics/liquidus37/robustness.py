"""Re-solve from separated starts. Keep competing phases and extra solutions visible."""

from itertools import combinations
import numpy as np
from scipy.optimize import root
from study37 import LAWS, save, TAGS, fmt
from exchange import add
from events36 import solids, coords, decode
from rubidium36 import drives


def run():
    add()
    rows = []
    guesses = [np.diff([0, i, j, 5]) / 5 for i, j in combinations(range(1, 5), 2)]
    starts = [coords(x, t) for x in guesses for t in (600.0, 850.0)]
    for name in ["JV12", "local", "Vlocal"]:
        law = LAWS[name]
        s, a = "LKC", "F"
        for tags in combinations(["L", "K", "C", "KC", "LC"], 3):
            solutions = []
            for init in starts:

                def equations(z):
                    x, t = decode(z)
                    if x.min() < 1e-7 or not 350 < t < 1500:
                        return 1.0e5 * (z - init) + 1.0e4
                    mu = law(s, a, x, t)
                    v = drives(s, a, mu, t)
                    return np.array([v[k] for k in tags])

                ans = root(equations, init, tol=1.0e-10)
                x, t = decode(ans.x)
                if (
                    x.min() < 1e-7
                    or not 350 < t < 1500
                    or max(abs(equations(ans.x))) > 1.0e-5
                ):
                    continue
                hit = next(
                    (
                        r
                        for r in solutions
                        if abs(t - r["T"]) < 1.0e-5
                        and abs(r["xL"] - x[0]) + abs(r["xK"] - x[1]) < 1.0e-6
                    ),
                    None,
                )
                if hit:
                    hit["hits"] += 1
                    continue
                d = solids(s, a, law(s, a, x, t), t)
                Y = np.array([d[k][1] for k in tags])
                remaining = max(v[0] for k, v in d.items() if k not in tags)
                cond = np.linalg.cond(Y)
                frac = np.linalg.solve(Y.T, x) if cond < 1.0e7 else np.full(3, np.nan)
                status = (
                    "preempted"
                    if remaining > 1.0e-5
                    else "dependent"
                    if cond >= 1.0e7
                    else "eutectic"
                    if frac.min() > 0
                    else "peritectic"
                )
                solutions.append(
                    dict(
                        law=name,
                        phases=" ".join(tags),
                        T=t,
                        xL=x[0],
                        xK=x[1],
                        xCs=x[2],
                        kind=status,
                        other_drive=remaining,
                        levers=fmt(frac),
                        hits=1,
                    )
                )
            rows.extend(solutions)
    save("multistart", rows)
    for name in ["JV12", "local", "Vlocal"]:
        for sp in TAGS[3:5]:
            assert any(
                q["law"] == name
                and set(sp[3].split()) == set(q["phases"].split())
                and q["kind"] in ["peritectic", "eutectic"]
                for q in rows
            )


if __name__ == "__main__":
    run()

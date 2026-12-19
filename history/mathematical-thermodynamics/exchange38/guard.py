"""Screen every discrete route for nominal stability at common sampled states."""

from itertools import combinations
from collections import defaultdict
import numpy as np
from core import DATA, BIG, SYS, save, correction, base_H, tangent, triads
from route import grammar, selected


def grid(s, a):
    n = len(s)
    N = 14 if n == 3 else 9
    xs = [np.diff([0, *q, N]) / N for q in combinations(range(1, N), n - 1)]
    xs += [np.array(DATA[i].x) for i in BIG if (DATA[i].s, DATA[i].a) == (s, a)]
    for j in range(n):
        for low in [0.0001, 0.01]:
            for x in [np.ones(n) / n, *np.eye(n)]:
                x = 0.9 * x + 0.1 / n
                x[j] = 0
                x = x / x.sum() * (1 - low)
                x[j] = low
                xs.append(x)
    return xs


def run():
    rules = dict(grammar())
    rules["Study37"] = selected()["Study37"][1]
    T = [450.0, 600.0, 750.0, 900.0, 1200.0, 1500.0]
    rows = []
    for s, a in SYS:
        xs = grid(s, a)
        D = np.array([tangent(x) for x in xs])
        groups = defaultdict(list)
        for r, ops in rules.items():
            groups[tuple(ops[z, a] for _, z in triads(s, a))].append(r)
        # Sum individual triples so a choice is always inherited on each subface.
        inc = {}
        for _, z in triads(s, a):
            for code in set(m[z, a] for m in rules.values()):
                inc[z, code] = np.array(
                    [correction(s, a, x, {(z, a): code})[2] for x in xs]
                )
        for parent in ["V12", "JV12"]:
            H = np.array([[base_H(s, a, x, t, parent) for x in xs] for t in T])
            for codes, members in groups.items():
                C = sum(inc[z, code] for (_, z), code in zip(triads(s, a), codes))
                ev = np.linalg.eigvalsh(D.transpose(0, 2, 1) @ (H + C) @ D) + 1
                i, j, _ = np.unravel_index(ev.argmin(), ev.shape)
                for name in members:
                    rows.append(
                        dict(
                            parent=parent,
                            name=name,
                            s=s,
                            a=a,
                            n=len(T) * len(xs),
                            low=ev.min(),
                            high=ev.max(),
                            T=T[i],
                            x="/".join(map(str, xs[j])),
                        )
                    )
    save("grid", rows)
    summary = []
    for name in rules:
        for parent in ("V12", "JV12"):
            v = [r for r in rows if r["name"] == name and r["parent"] == parent]
            worst = min(v, key=lambda r: r["low"])
            summary.append(
                dict(
                    parent=parent,
                    name=name,
                    low=worst["low"],
                    worst=worst["s"] + worst["a"],
                    n=sum(r["n"] for r in v),
                )
            )
    save("guard", summary)
    print(
        "minimum",
        min(q["low"] for q in summary),
        "negative",
        sum(q["low"] <= 0 for q in summary),
    )


if __name__ == "__main__":
    run()

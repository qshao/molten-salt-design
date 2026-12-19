"""Numerical scans of a pair of polar extensions on the measured cuts."""

import argparse
import time
import numpy as np
import pandas as pd
from base import OUT, X, DATA, N, L, groups, root, anchor
from polar import Polar, get

cuts = {
    "10a": list(range(749, 752)),
    "10b": list(range(752, 757)),
    "10c": list(range(757, 764)),
    "10d": list(range(764, 768)),
    "8a": list(range(722, 737)),
    "8b": list(range(737, 749)),
}


def interp(k, u):
    ids = cuts[k]
    idx = coord(k)
    x, y = X(ids[0]), X(ids[-1])
    return x + (y - x) * ((u - x[idx]) / (y[idx] - x[idx]))


def coord(k):
    return 0 if k in ("10a", "10b", "8a") else 2


def grid(k, n, extend=False):
    ids = cuts[k]
    idx = coord(k)
    a, b = X(ids[0])[idx], X(ids[-1])[idx]
    if extend and k in ("10a", "10b"):
        a, b = min(0.17, a), max(0.32, b)
    return np.linspace(a, b, n)


def variation(T):
    # Count reversals after discarding excursions under 1K.
    up = 0
    low = high = T[0]
    count = 0
    for t in T:
        low = min(low, t)
        high = max(high, t)
        if t - low >= 1 and up <= 0:
            count += up == -1
            up = 1
            high = t
        elif high - t >= 1 and up >= 0:
            count += up == 1
            up = -1
            low = t
    return count


def summarize(df):
    rows = []
    for (group, cut, shape), g in df.groupby(["group", "cut", "shape"]):
        t = g["T"].values
        y = g.fraction.values
        e = g.phase.values
        dt = np.diff(t)
        dy = np.diff(y)
        use = e[1:] == e[:-1]
        reversals = np.diff(np.sign(dt)) != 0
        jumps = abs(dt)
        rows.append(
            dict(
                group=group,
                cut=cut,
                shape=shape,
                n=len(t),
                minT=min(t),
                maxT=max(t),
                changes=np.sum(~use),
                turns=sum(reversals),
                smooth_turns=sum(reversals & use[1:] & use[:-1]),
                turns_above_1K=variation(t),
                variation=np.sum(jumps),
                jump=max(jumps),
                jump_same=max(jumps[use]),
                max_grad_1pct=0.01 * np.max(jumps / dy),
                phase_grad_1pct=0.01 * np.max((jumps / dy)[use]),
            )
        )
    return pd.DataFrame(rows)


def run(n, groups_, name):
    rows = []
    tic = time.monotonic()
    for group in groups_:
        o, Q = get(group)
        for cut in cuts:
            if DATA[cuts[cut][0]].s != o.s:
                continue
            evals = [Polar(o, Q, side) for side in [1, -1]]
            starts = [None] * 2
            for u in grid(cut, n):
                x = interp(cut, u)
                qs = []
                for k, h in enumerate(evals):
                    q, z = h.value(x, start=starts[k])
                    starts[k] = z
                    qs.append(q)
                assert x @ (qs[1] - qs[0]) > -1e-6
                for label, q in [
                    ("minG", qs[0]),
                    ("maxG", qs[1]),
                    ("midG", np.mean(qs, axis=0)),
                    ("study38", np.zeros(3)),
                ]:
                    T, phase = root(o.s, x, q)
                    rows.append(
                        dict(
                            group=group,
                            cut=cut,
                            shape=label,
                            fraction=u,
                            T=T,
                            phase=phase,
                            g_delta=x @ q,
                            p0=q[0],
                            p1=q[1],
                            p2=q[2],
                        )
                    )
            print(group, cut, round(time.monotonic() - tic, 2), flush=True)
            pd.DataFrame(rows).to_csv(OUT / (name + ".csv"), index=False)
    stats = summarize(pd.DataFrame(rows))
    print(stats.round(3).to_string(index=False))
    stats.to_csv(OUT / (name + "_summary.csv"), index=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--n", type=int, default=401)
    p.add_argument("--groups", nargs="+", default=["sodium", "lithium"])
    p.add_argument("--name", default="cuts")
    a = p.parse_args()
    run(a.n, a.groups, a.name)

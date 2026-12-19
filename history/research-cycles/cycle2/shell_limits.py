"""Optimistic bounds for all nonnegative fixed-shell cluster weights.

An upper weight and sharing convention are given. No cluster weights are
estimated. A lower boundary can be excluded by an upper enclosure on every
chemical potential simultaneously. An upper boundary can be excluded using
any single competing precipitate.
"""

import numpy as np
from functools import lru_cache
from math import factorial
from context41 import DATA, R, OUT, save, states, fmt
from surfaces import variants
from environments import data
from scipy.optimize import brentq

SHELLS = (6, 12, 18, 24)
BASES = ("pair38", "SP", "drop_overlap", "study38")


@lru_cache(24)
def support(n):
    idx = np.array(
        [(i, j, n - i - j) for i in range(1, n - 1) for j in range(1, n - i)]
    )
    h = [factorial(i) for i in range(n + 1)]
    w = np.array([h[n] // (h[i] * h[j] * h[k]) for i, j, k in idx], float)
    return idx, w


def point(x, n):
    idx, w = support(n)
    p = w * np.prod(x**idx, axis=1)
    assert abs(p.sum() - 1 + sum((1 - x) ** n) - sum(x**n)) < 1e-10
    return idx / x - n, p


def interval(y, d, p, W, full=False):
    score = d @ y

    def ends(sign):
        order = np.argsort(sign * score)
        a = score[order]
        z = W * p[order]
        s = 1 + np.r_[0, np.cumsum(z)]
        v = np.r_[0, np.cumsum(z * a)]
        f = np.log(s) + v / s
        if sign < 0:
            k = np.argmax(f)
            return f[k], s[k] - 1.0, k
        q = v[:-1] - a * s[:-1] - 0.0
        interior = (s[:-1] < q) & (q < s[1:])
        g = np.where(interior, np.log(np.maximum(1.0, q)) + 1 + a, np.inf)
        return min(g.min(), f.min())

    hi = ends(-1)
    if full:
        return ends(1), hi[0], hi[1]
    return hi[0]


def endpoints(m, s, x, t, n, w, active, share=6, Wsolid=2500):
    d, p = point(x, n)
    mu = m(s, "F", x, t)
    scale = R * t / share

    def leaders(mu):
        return max(states(s, "F", mu, t, Wsolid).items(), key=lambda r: r[1][0])

    k, (v, y) = leaders(mu)
    if active == "hot":
        lo, hi, z = interval(y, d, p, w, True)
        after = v - hi * scale
        # One-sided exclusion using a single available solid.
        if v <= 0:
            q = 0.0
        else:

            def f(b):
                return v - scale * interval(y, d, p, b)

            q = brentq(f, 0, 1.0e10) if f(1.0e10) < 0 else np.inf
        return dict(
            phase=k,
            y=fmt(y),
            before=v,
            ceiling=hi * scale,
            remaining=after,
            bound_solid=k,
            excluded=int(after > 1e-6),
            partition=z,
            weight_floor=q,
        )
    # All state drives are monotone in every component's chemical potential.
    upper = mu - scale * np.array([interval(u, d, p, w, True)[0] for u in np.eye(3)])
    kmax, (vmax, u) = leaders(upper)
    return dict(
        phase=k,
        y=fmt(y),
        before=v,
        ceiling=vmax - v,
        remaining=vmax,
        bound_solid=kmax,
        excluded=int(vmax < -1e-6),
        partition="",
        weight_floor="",
    )


def run():
    ms = variants()
    rows = []
    ids = [
        i
        for i, q in enumerate(DATA)
        if i
        in [
            515,
            517,
            523,
            524,
            719,
            721,
            731,
            732,
            733,
            735,
            736,
            750,
            751,
            758,
            759,
            760,
            761,
            762,
            763,
        ]
    ]
    for i in ids:
        q = DATA[i]
        x = np.array(q.x)
        w = data(q.s, q.a)[-1][0][1]
        for name in BASES:
            for tag, sgn in [("hot", 1), ("cold", -1)]:
                for n in SHELLS:
                    for weight in (w, 6.0):
                        t = q.t + 10 * sgn
                        r = endpoints(ms[name], q.s, x, t, n, weight, tag)
                        rows.append(
                            dict(
                                id=i,
                                base=name,
                                system=q.s,
                                T=t,
                                side=tag,
                                draws=n,
                                cap=weight,
                                kind="inherited" if weight == w else "six",
                                share=6,
                                **r,
                            )
                        )
    save(OUT / "shell_limits.csv", rows)
    for r in rows:
        if (
            r["id"] in (517, 523, 524, 751)
            and r["side"] == ("cold" if r["id"] == 751 else "hot")
            and r["kind"] == "inherited"
            and r["draws"] == 12
        ):
            print(
                r["id"],
                r["base"],
                *[
                    round(r[col], 2) if r[col] != "" else "-"
                    for col in ("before", "ceiling", "remaining", "weight_floor")
                ],
            )


if __name__ == "__main__":
    run()

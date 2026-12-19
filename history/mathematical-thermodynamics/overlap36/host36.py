"""First solid along a specified addition path under paired input perturbations."""

from dataclasses import replace
import multiprocessing as mp
import os
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from audit36 import LAWS
from compatible36 import potential
from neighbor36 import change
from volume36 import shift
from rubidium36 import mixed, drives
from combine36 import NEIGHBORS, VOLS
from ladder35 import save, R
from multi36 import host, U10
from stress36 import design

SITE = ("V12", "JV12", "JV1", "C1")
FRACTIONS = (0.0, 0.01, 0.02, U10, 0.03, 0.04, 0.043, 0.05, 0.10)
F = "F"


def point(key, u, r):
    s = "LNKC" if u else "LNK"
    x = host(u) if u else host(0.0)[:3]
    diff = potential(replace(LAWS["C1"], shift=r), s, F, x)[0]
    entropy = shift(VOLS[key.removeprefix("J")], s, F, x, r)[0]
    if key.startswith("J"):
        entropy = entropy + change(NEIGHBORS["J"], s, F, x, r)[0]

    def inner(t):
        mu = mixed(s, F, x, t, "S", r, full=False)[0] + diff + R * t * entropy
        return drives(s, F, mu, t)

    t = brentq(lambda t: max(inner(t).values()), 400.0, 1550.0, xtol=1.0e-8)
    vals = inner(t)
    return (
        t,
        max(vals, key=vals.get),
        vals["LN"] - vals["NK"],
        max(d for k, d in vals.items() if k not in ("LN", "NK")),
    )


def scenario(z):
    typ, j, off = z
    r = tuple(off)
    points = []
    switches = []
    for key in SITE:

        @lru_cache(None)
        def hit(u):
            return point(key, u, r)

        for u in FRACTIONS:
            points.append([key, typ, j, u, *hit(u)])
        t0, a, da, _ = hit(0.0)
        t1, b, db, _ = hit(0.10)
        status = "no_bracket"
        root, t, gap, left, right = [np.nan] * 5
        if da * db < 0:
            root = brentq(lambda u: hit(u)[2], 0.0, 0.10, xtol=1.0e-11)
            t, _, d, gap = hit(root)
            assert abs(d) < 1.0e-4
            eps = min(1.0e-5, root / 2, (0.10 - root) / 2)
            left = (t - hit(root - eps)[0]) / eps
            right = (hit(root + eps)[0] - t) / eps
            status = "minimum" if gap < 0 and left < 0 < right else "other"
        switches.append(
            [
                key,
                typ,
                j,
                a,
                b,
                status,
                root,
                t,
                gap,
                left,
                right,
                t0,
                t1,
                hit(U10)[0],
                hit(U10)[1],
            ]
        )
    return points, switches


def main():
    tests = [q for q in design() if q[0] in ("central", "joint")]
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as p:
        rows = p.map(scenario, tests, chunksize=2)
    points = [q for p, _ in rows for q in p]
    switches = [q for _, s in rows for q in s]
    save("host_points", "law test i xCs T phase LN_minus_NK other", points)
    save(
        "host_switch",
        "law test i start end status xCs T other left right host S6 INL phase_INL",
        switches,
    )
    output = []
    for k in SITE:
        group = [q for q in switches if q[0] == k and q[1] == "joint"]
        m = [q for q in group if q[5] == "minimum"]

        def hits(q):
            return abs(q[13] - 726.05) < 10 and abs(q[12] - 729.50) < 10

        output.append(
            [
                k,
                len(group),
                len(m),
                *np.quantile([q[6] for q in m], [0.05, 0.5, 0.95]),
                sum(q[-1] == "LN" for q in group),
                sum(q[-1] == "NK" for q in group),
                sum(map(hits, group)),
                sum(hits(q) and abs(q[12] - 725.50) < 10 for q in group),
            ]
        )
    save(
        "host_summary",
        "law n minima x05 x50 x95 LN_INL NK_INL pass_both pass_with_cooling",
        output,
    )


if __name__ == "__main__":
    main()

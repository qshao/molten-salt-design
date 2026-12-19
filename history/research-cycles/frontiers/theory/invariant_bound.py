"""Invariant supports imply a lower bound on a liquid excess without the liquid assay."""

from itertools import product
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from interval import (
    I,
    IR,
    OUT,
    anchor,
    N,
    L,
    inv,
    diff,
    drives,
    feed,
    temp,
    log,
    exp,
    dot,
    plus,
    minus,
    mix,
    down,
    up,
    dec,
    times,
    standards,
)
from stress import hull
from base import MODELS, DATA, R


def logsum(v):
    e = list(map(exp, v))
    return log(sum(e)), times(1 / sum(e), e)


def solution(r, H, c, t):
    a = H / (IR * t) - r
    v = exp(-a)
    # At equality of the substituted host chemical potential with the stable
    # reference, the solute substitution becomes min(c,exp(r-H/RT)).
    assert v < 1
    free = log(1 - v)
    cap = log(1 - c) + c * (log(c) + a) / (1 - c)
    if v <= c:
        return free, v
    if v >= c:
        return cap, c
    return hull([cap, free]), I([v.a, c.b])


def plane(i, t, delta=0, measure=None):
    if i == 14:
        return inv(L, t)
    s = DATA[i].s
    r = [I(0)] * len(s)
    a = b = I(0)
    if "NK" in s:
        r[s.index("K")], a = solution(r[0], 24770 + delta, I(".05"), t)
    if "KC" in s:
        r[s.index("C")], b = solution(r[s.index("K")], 10448 + delta, I(".25"), t)
    if measure is not None:
        if i == 15:
            na, k, c = measure
            bc = c / (1 - b)
            ak = (k - b * bc) / (1 - a)
            assert bc > 0 and ak > 0 and na - a * ak > 0
        else:
            assert measure[0] > a + b and measure[1] > 0
    return minus(r, diff(s, t))


def bound(i, t, delta=0, x=None, floor=I(0)):
    p = plane(i, t, delta, x)
    if floor > 0:
        w = times(1 / (1 - floor), minus(p, times(floor, list(map(log, x)))))
    else:
        w = p
    v, b = logsum(w)
    return (1 - floor) * IR * t * v, b, p


def assumed():
    source = (
        OUT.parents[2]
        / "mathematical-thermodynamics"
        / "overlap36"
        / "inputs"
        / "ternary.csv"
    )
    z = pd.read_csv(source, dtype=str)
    for i in [3, 4, 5, 14, 15]:
        yield i, DATA[i].source, temp(i), feed(i)
    for row in z[z.source.isin(["D8_57", "D8_58"])].itertuples():
        x = [I(a) for a in (row.a, row.b, row.c)]
        assert 1 in sum(x)
        yield 15, row.source, I(row.T), x


def ideal_limit(i):
    T = temp(i)

    def f(t):
        return down(bound(i, dec(t))[0])

    if i in (3, 4, 5, 15):
        r = brentq(f, down(T - 80), up(T + 10))
        lo = dec(r) - I("1e-7")
        hi = dec(r) + I("1e-7")
        assert bound(i, lo)[0] < 0 and bound(i, hi)[0] > 0
        return lo, hi
    return None


def support_check(i, x, t, m):
    val, b, p = bound(i, t, x=x, floor=m)
    s = DATA[i].s
    z = np.array([float(v.mid) for v in b])
    u = float(t.mid)
    list(map(log, b))
    item = dict(
        m=up(m) if m > 0 else 0,
        lower_Jmol=down(val),
        upper_Jmol=up(val),
        sum_activities=down(sum(map(exp, p))),
        feed_excess=down(IR * t * dot(x, minus(p, list(map(log, x))))),
        **{"test_" + k: z[j] for j, k in enumerate(s)},
    )
    for model in MODELS:
        mu = MODELS[model](s, "F", z, u)
        item[model] = z @ (mu - R * u * np.log(z))
    return item


def broad():
    summaries = []
    points = []
    for i, name, t, x in assumed():
        rr = ideal_limit(i)
        for m in [I(0), I(".12"), I(".3")]:
            for offset in [-10, 0, 10]:
                u = t + offset
                pts = support_check(i, x, u, m)
                points.append(
                    dict(i=i, source=name, offset=offset, T=float(u.mid), **pts)
                )
        for adj in [0, -1000, -2000, -3000, -5000] if i in [3, 5, 15] else [0]:
            lo = 1.0e10
            hi = -1.0e10
            for j in range(320):
                z = t - 10 + I([j / 16, (j + 1) / 16])
                v, b, p = bound(i, z, adj, x)
                lo = min(lo, down(v))
                hi = max(hi, up(v))
            a = dict(
                i=i, source=name, T=float(t.mid), shift=adj, min_Jmol=lo, max_Jmol=hi
            )
            if rr is not None and adj == 0:
                a["ideal_low"] = down(rr[0])
                a["ideal_high"] = up(rr[1])
                a["Tgap"] = down(t - rr[1])
            summaries.append(a)
    df = pd.DataFrame(summaries)
    df.to_csv(OUT / "monomer_windows.csv", index=False)
    print(df.query("i==15 or shift==0").round(4).to_string(index=False))
    pd.DataFrame(points).to_csv(OUT / "monomer_points.csv", index=False)


def run():
    broad()


if __name__ == "__main__":
    run()

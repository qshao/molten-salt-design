"""Verify all fixed data contacts at high precision, independent of cone tolerances.

Read a saved correction as a decimal rational. Rebuild the exact invariant from
the specified standards. The three-coordinate liquid model is reconstructed
using the coefficient arrays only. All operations on these values use mpmath.iv.
"""

from functools import lru_cache
from itertools import permutations
import csv
import numpy as np
import pandas as pd
from mpmath import iv
from base import OUT, N, L, X, DATA, R, anchor, base, d
from audit import params, V12, matrices, C1, costs
from rubidium36 import state_args

iv.dps = 52
I = iv.mpf
exp = iv.exp
log = iv.log
sqrt = iv.sqrt
IR = I(float(R))


def f(v):
    return I(float(v))


def dec(v):
    return I(str(v))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def plus(a, b):
    return [x + y for x, y in zip(a, b)]


def minus(a, b):
    return [x - y for x, y in zip(a, b)]


def times(a, b):
    return [a * y for y in b]


def mv(M, x):
    return [dot(row, x) for row in M]


def down(v):
    return np.nextafter(float(v.a), -np.inf)


def up(v):
    return np.nextafter(float(v.b), np.inf)


def feed(i):
    # Keep every archived decimal coordinate by a common normalization.
    x = [dec(z) for z in X(i)]
    return times(1 / sum(x), x)


def temp(i):
    return dec(DATA[i].t)


@lru_cache(None)
def coefficients(s):
    rad, k, eta, W, parts, chi = state_args(s, "F", "S")
    assert eta == 1 / 6
    A = [[f(v) for v in row] for row in matrices(C1, s, "F")]
    return list(map(f, rad)), list(map(f, k)), I(1) / 6, W, parts, chi, A


def thermal(s, t):
    rad, k, eta, W, parts, chi, A = coefficients(s)
    n = len(s)
    G = []
    H = []
    for i in range(n):
        gi = []
        hi = []
        for j in range(n):
            g = f(W[i, j]) + IR * t * f(chi[i, j])
            h = f(W[i, j])
            for w, E, o in parts:
                w, e, c = f(w[i, j]), f(E[i, j]), f(o)
                assert w >= 0
                u = exp(e / (IR * t) - c)
                q = 1 / (1 + exp(c))
                g += w * (q * e - IR * t * log((1 + u) / (1 + exp(-c))))
                h += w * e * (q - u / (1 + u))
            gi.append(g)
            hi.append(h)
        G.append(gi)
        H.append(hi)
    return G, H


def mix(s, x, t, G=None):
    # Partial mixing potentials in units RT, defined on occupied species only.
    rad, k, eta, W, parts, chi, A = coefficients(s)
    if G is None:
        G = thermal(s, t)[0]
    n = len(x)
    Rbar = dot(rad, [a * b for a, b in zip(x, k)]) / dot(x, k)
    radial = [eta * k[i] * (rad[i] - Rbar) ** 2 / 2 for i in range(n)]
    row = mv(G, x)
    pair = dot(x, row) / 2
    x2 = [v**2 for v in x]
    B = mv(A, x)
    D = mv(list(zip(*A)), x2)
    block = dot(x2, B)
    r = [
        log(x[i])
        + (radial[i] + row[i] - pair + 2 * x[i] * B[i] + D[i] - 2 * block) / (IR * t)
        for i in range(n)
    ]
    if n == 2:
        return r
    weight = f(params(V12, s, "F")[1][0])
    e = [exp(-12 * y) for y in x]
    a = [1 - v for v in e]
    p = weight * a[0] * a[1] * a[2]
    g = -log(1 + p) / 6
    grad = [-2 * p * e[i] / (a[i] * (1 + p)) for i in range(3)]
    prod = 6 * x[0] * x[1] * x[2]
    u = log(I(6) / 5) if s == N else x[2] - x[1]
    g += prod * u
    grad = [v + prod * u / x[i] for i, v in enumerate(grad)]
    if s == L:
        grad[1] -= prod
        grad[2] += prod
    scale = g - dot(x, grad)
    return [r[i] + grad[i] + scale for i in range(3)]


@lru_cache(None)
def standards(s):
    raw = costs.__globals__["standard"](s, "F")
    return [list(map(f, row)) for row in raw.T]


def diff(s, t):
    return [
        (h + t * (b + c * t + e * log(t)) + f0 / t) / (IR * t)
        for tm, h, b, c, e, f0 in standards(s)
    ]


def inv(s, t):
    v = diff(s, t)
    if s == N:
        u = exp(-24770 / (IR * t))
        z = exp(log(1 - u) - 10448 / (IR * t))
        assert 0 < u < I(".05") and 0 < z < I(".25")
        x = feed(15)
        b = x[2] / (1 - z)
        a = (x[1] - z * b) / (1 - u)
        assert a > 0 and b > 0 and x[0] - a * u > 0
        return minus([0, log(1 - u), log(1 - z)], v)
    return [-v[0], -v[1], 2 * (-22300 + I("18.011") * t) / (IR * t) + v[0]]


def solution(host, solute, c):
    u = 1 / (1 + exp(host - solute))
    if u <= c:
        return log(exp(host) + exp(solute))
    if u >= c:
        return (1 - c) * (host - log(1 - c)) + c * (solute - log(c))
    # If an interval straddles the active-set boundary, hull both formulas.
    free = log(exp(host) + exp(solute))
    capped = (1 - c) * (host - log(1 - c)) + c * (solute - log(c))
    return I([min(free.a, capped.a), max(free.b, capped.b)])


def drives(s, mu, t):
    r = plus(mu, diff(s, t))
    out = dict(zip(s, r))
    out["KC"] = solution(r[2], r[1] - 10448 / (IR * t), I(".25"))
    if s == N:
        out["NK"] = solution(r[1], r[0] - 24770 / (IR * t), I(".05"))
    if s == L:
        out["LC"] = (mu[0] + mu[2]) / 2 - (-22300 + I("18.011") * t) / (IR * t)
    return out


def limit(m, t=I("851.2")):
    x, y = feed(15), feed(751)
    U = temp(751) - 10
    r = [sqrt(a * b) for a, b in zip(x, y)]
    rho = sum(r)
    ell = [log(b / a) for a, b in zip(x, y)]
    z = []
    for i in range(3):
        a = rho + (1 - rho * rho) / (2 * r[i])
        z.append(ell[i] / 2 + log(a + sqrt(a * a - 1)))
    active = plus(minus(inv(N, t), mix(N, x, t)), mix(N, x, U))
    D = plus(active, diff(N, U))
    M = m + (-D[0] - m * ell[0]) / z[0]
    # Bound all other drives by linear interpolation of the pure gains.
    gain = plus(times(m, ell), times(M - m, z))
    check = drives(N, plus(active, gain), U)
    assert all(check[k] < 0 for k in ("K", "C", "NK", "KC"))
    # Optimal other coordinates from equality in the residual CS condition.
    scalar = log((1 - x[0] * exp(z[0])) / (r[1] + r[2]))
    delta = [z[0], ell[1] / 2 + scalar, ell[2] / 2 + scalar]
    q751 = minus(plus(active, plus(times(m, ell), times(M - m, delta))), mix(N, y, U))
    return M, q751


def proof(name, source, edge, m, M, t0, rad):
    s = DATA[source[0]["i"]].s
    e = anchor[s]
    C = M - m
    q = {r["i"]: [I(r["q" + str(k)]) for k in range(3)] for r in source}
    q[e] = minus(inv(s, temp(e)), mix(s, feed(e), temp(e)))
    if name == "limiting":
        q[751] = limit(m)[1]
    p = {i: plus(v, mix(s, feed(i), t0)) for i, v in q.items()}
    z = {i: minus(v, times(m, list(map(log, feed(i))))) for i, v in p.items()}
    results = []
    for i, j in permutations(q, 2):
        if name == "limiting" and {i, j} == {15, 751}:
            continue
        r = dot(feed(i), [exp(v / C) for v in minus(z[j], z[i])])
        results.append(("contact", i, str(j), down(C * (1 - r))))
    for i in q:
        if i == e:
            continue
        for sign in (-1, 1):
            if sign == -1 and i == 751 and name == "limiting":
                continue
            t = temp(i) + sign * rad
            D = drives(s, plus(mix(s, feed(i), t), q[i]), t)
            v = (
                max(down(z) for z in D.values())
                if sign == -1
                else -max(up(z) for z in D.values())
            )
            results.append(("high" if sign == 1 else "low", i, "", v))
    bins = {s.replace(k, ""): thermal(s.replace(k, ""), t0)[0] for k in s}
    for r in edge:
        i, side, omit = int(r["i"]), int(r["side"]), int(r["omit"])
        pair = s.replace(s[omit], "")
        ix = [k for k in range(3) if k != omit]
        u = I(r["u"])
        y = [u, 1 - u]
        partial = mix(pair, y, t0, bins[pair])
        diff = minus(partial, [p[i][k] for k in ix])
        h = [log(y[j] / feed(i)[k]) for j, k in enumerate(ix)]
        # The convex function on the edge lies above its supporting line at u.
        # Both endpoint values of that line must be positive.
        line = minus(diff, times(m, h)) if side == 1 else minus(times(M, h), diff)
        results.append(("edge", i, pair + "_" + str(side), min(map(down, line))))
    df = pd.DataFrame(results, columns=["check", "i", "target", "lower_slack"])
    df["group"] = name
    assert df.lower_slack.min() > 0, df.nsmallest(3, "lower_slack")
    return df


def run():
    table = list(csv.DictReader((OUT / "total.csv").open()))
    for r in table:
        r["i"] = int(r["i"])
    edge = list(csv.DictReader((OUT / "total_edge.csv").open()))
    fit = list(csv.DictReader((OUT / "total_fit.csv").open()))
    checks = []
    for v in fit:
        name = v["group"]
        m = I(v["m"])
        M = limit(m)[0] if name == "limiting" else I(v["M"])
        t0 = I(v["t0"])
        rad = I(10) if name in ("sharp", "limiting", "spread") else I("9.5")
        rows = proof(
            name,
            [r for r in table if r["group"] == name],
            [r for r in edge if r["group"] == name],
            m,
            M,
            t0,
            rad,
        )
        print(
            name,
            len(rows),
            rows.groupby("check").lower_slack.min().to_dict(),
            flush=True,
        )
        checks.append(rows)
    pd.concat(checks).to_csv(OUT / "interval_checks.csv", index=False)
    rows = []
    for v in ("0", ".08", ".12", ".2", ".24", ".4", ".5"):
        a = limit(I(v))[0]
        rows.append(dict(m=v, low=down(a), high=up(a)))
    pd.DataFrame(rows).to_csv(OUT / "interval_limit.csv", index=False)
    print(pd.DataFrame(rows).to_string(index=False, float_format=lambda x: f"{x:.15f}"))


if __name__ == "__main__":
    run()

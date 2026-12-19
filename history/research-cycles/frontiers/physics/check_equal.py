"""Interval verification of the association screen. Only a tangent proposal uses floats."""

from functools import lru_cache
from pathlib import Path
import numpy as np
import pandas as pd
from equal import Pair, faces, grouped, best_tilt, support_residual, OUT
from interval import (
    I,
    IR,
    feed,
    temp,
    inv,
    mix,
    drives,
    thermal,
    diff,
    dot,
    minus,
    plus,
    times,
    exp,
    log,
    up,
    down,
    dec,
    iv,
    N,
    L,
)
from stress import hull


def ip(v):
    return [dec(q) for q in v]


def ids(k):
    return [i for i in range(3) if i != k]


def central(v):
    return np.array([float(t.mid) for t in v])


def edges(s, p, t, guess):
    F = []
    B = []
    for i in range(3):
        ix = ids(i)
        pair = s.replace(s[i], "")
        h = thermal(pair, t)[0]
        v = [p[j] for j in ix]

        def slope(u):
            z = minus(mix(pair, [u, 1 - u], t, h), v)
            return z[0] - z[1]

        center = dec(guess[i, ix[0]])
        pad = I("1e-12")
        while True:
            a = center - pad
            b = center + pad
            assert a > 0 and b < 1
            if slope(a) < 0 and slope(b) > 0:
                break
            pad *= 2
        u = hull([a, b])
        # Use the tangent at the trial center and the supporting value there.
        b0 = [center, 1 - center]
        e = minus(v, mix(pair, b0, t, h))
        val = dot(b0, e)
        support = dot([u, 1 - u], e)
        F.append(hull([val, support]))
        y = [u, 1 - u]
        y.insert(i, I(0))
        B.append(y)
    return F, B


def table(p, x, n, F=None, B=None):
    V = [exp(n * v) for v in p]
    q = [[v if j == i else I(0) for j in range(3)] for i, v in enumerate(V)]
    if F is None:
        return V + [1 - sum(V)], q + [minus(x, V)]
    A = [exp(n * v) for v in F]
    Z = [times(a, b) for a, b in zip(A, B)]
    P = V + [A[i] - sum(V[j] for j in ids(i)) for i in range(3)] + [1 - sum(A) + sum(V)]
    Q = q + [[I(0) if i == j else Z[i][j] - V[j] for j in range(3)] for i in range(3)]
    Q.append([x[j] + V[j] - sum(Z[i][j] for i in ids(j)) for j in range(3)])
    return P, Q


def occupancy(P, Q, n):
    vals = []
    for i, p in enumerate(P):
        vals.append((up(p), i, -1, "negative mass"))
        if i < 3:
            continue
        if len(P) == 4:
            for j in range(3):
                vals.append((up(Q[i][j]), i, j, "negative moment"))
                vals.append((up((n - 1) * p / n - Q[i][j]), i, j, "exceeds count"))
        else:
            for j in range(3):
                if i != 3 + j:
                    vals.append((up(Q[i][j] - p / n), i, j, "below one"))
    return min(vals)


def verify_tangent(n, P, Q, y, p, k, d0, weights):
    lam, mu = ip(weights)
    assert lam >= 0 and mu >= 0
    c = [mu * v + int(i == k) for i, v in enumerate(y)]
    rhs = I(0)
    for a, b, u in zip(P, Q, d0):
        d = dec(u)
        r = dec(max(-1.0, u))
        assert r >= -1
        A = lam * exp(d) + mu * (1 + r) * exp(r)
        B = lam * (exp(d) * (1 - d) - 1) - mu * r * r * exp(r)
        rhs -= a * B / n
        c = minus(c, times(A, b))
    for i, t in enumerate(c):
        lo = dot(p, y) / y[i] - p[i]
        hi = -p[i]
        rhs += hull([t * lo, t * hi])
    return min(up(rhs), up(-p[k]))


def prepare(o, band=None):
    T = temp(o.i) if band is None else I(band)
    U = temp(o.j) - 10
    t = T if o.ref is not None else U
    x = feed(o.i)
    y = feed(o.j)
    p = inv(o.s, T)
    offset = [I(0)] * 3
    if o.ref is not None:
        offset = minus(mix(o.s, y, U), mix(o.s, y, T))
    else:
        p = plus(minus(p, mix(o.s, x, T)), mix(o.s, x, U))
    F, B = edges(o.s, p, t, faces(o)[1])
    return T, U, t, x, y, p, offset, F, B


def test(o, n, binary, info):
    T, U, t, x, y, p, offset, F, B = info
    P, Q = table(p, x, n, *((F, B) if binary else ()))
    slack, i, j, reason = occupancy(P, Q, n)
    r = dict(
        i=o.i,
        j=o.j,
        at_invariant=o.ref is not None,
        binary=binary,
        n=n,
        Tlo=down(T),
        Thi=up(T),
        category=i,
        species=j,
        occupancy_upper=slack,
        reason=reason,
        excluded=True,
    )
    if slack < 0:
        return r
    # Tangency locations are arbitrary. Propose at midpoint, validate separately.
    P0, Q0 = grouped(o.p, o.x, n, *(faces(o) if binary else ()))
    if min(P0) <= 0:
        r.update(excluded=False, reason="invalid center")
        return r
    inc = []
    for k in range(3):
        z, mult, *_ = best_tilt(n, P0, Q0, o.y, k)
        d0 = n * (Q0 @ z) / P0
        value = verify_tangent(n, P, Q, y, p, k, d0, mult)
        inc.append(I(float(value)))
        r["z" + str(k)] = value
    D = drives(o.s, plus(plus(p, inc), offset), U)
    mx = max(up(v) for v in D.values())
    r.update(excluded=mx < 0, reason="tilt", drive_upper=mx)
    r.update({"upper_" + k: up(v) for k, v in D.items()})
    if o.ref is not None:
        H = drives(o.s, plus(p, inc), T)
        beta = (1 / T - 1 / U) / IR
        r.update({"H_" + k: up(v / beta) for k, v in H.items()})
        r["enthalpy_max"] = max(up(v / beta) for v in H.values())
    return r


def run():
    rows = []
    f = []
    for i, j in [(15, 751), (15, 750), (14, 737), (14, 723)]:
        for before in [False, True]:
            o = Pair(i, j, ref=float(temp(i).mid) if before else None)
            info = prepare(o)
            for omit, (F, B) in enumerate(zip(*info[-2:])):
                ix = ids(omit)
                f.append(
                    dict(
                        i=i,
                        j=j,
                        at_invariant=before,
                        omitted=omit,
                        flo=down(F),
                        fhi=up(F),
                        firstlo=down(B[ix[0]]),
                        firsthi=up(B[ix[0]]),
                    )
                )
            for binary in [False, True]:
                for n in range(1, 20):
                    r = test(o, n, binary, info)
                    rows.append(r)
                    if not r["excluded"]:
                        break
                print(i, j, before, binary, n - 1)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "associates_verified.csv", index=False)
    pd.DataFrame(f).to_csv(OUT / "associates_faces.csv", index=False)
    print(
        df.query('j==751 and at_invariant and binary and reason=="tilt"')[
            ["n", "drive_upper", "enthalpy_max"]
        ]
    )


if __name__ == "__main__":
    run()

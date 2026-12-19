"""Enclose a melting heat over the entire allowed interval using fixed dual weights."""

from support import (
    np,
    pd,
    ledger,
    shift,
    values,
    partial,
    support,
    solve,
    OUT,
    c,
    MODELS,
    R,
)
from joint import sample
from interval import (
    I,
    f,
    dec,
    dot,
    mv,
    thermal,
    coefficients,
    feed,
    temp,
    IR,
    exp,
    log,
    up,
    down,
    mix,
    plus,
    times,
    minus,
)
from functools import lru_cache
from itertools import combinations
from dataclasses import replace


def molecular(s, x, t):
    rad, k, eta, W, parts, chi, A = coefficients(s)
    h = thermal(s, t)[1]
    x2 = [a * a for a in x]
    B = mv(A, x)
    D = mv(list(zip(*A)), x2)
    block = dot(x2, B)
    r = dot(rad, [a * b for a, b in zip(x, k)]) / dot(x, k)
    row = mv(h, x)
    out = [
        eta * k[i] * (rad[i] - r) ** 2 / 2
        + row[i]
        - dot(row, x) / 2
        + 2 * x[i] * B[i]
        + D[i]
        - 2 * block
        for i in range(len(s))
    ]
    return times(IR * t, mix(s, x, t)), out


def cp_upper(s, x, a, b):
    parts = coefficients(s)[4]
    c = [I(0) for _ in x]
    t = I([a.a, b.b])
    for i, j in combinations(range(len(x)), 2):
        pair = I(0)
        for w, e, z in parts:
            p = 1 / (1 + exp(f(z) - f(e[i, j]) / (IR * t)))
            pair += f(w[i, j]) * f(e[i, j]) ** 2 * p * (1 - p) / (IR * t**2)
        for k in range(len(x)):
            c[k] += pair * ((x[j] if i == k else x[i] if j == k else 0) - x[i] * x[j])
    return c


def empirical(s, x, t):
    def deriv(A, i, j):
        a, b, h = map(f, A)
        u = (1 + x[i] - x[j]) / 2
        g = a + u * (b + h * u)
        d = (b + 2 * h * u) / 2
        v = [I(0) for a in x]
        v[i] = x[j] * (g + x[i] * d)
        v[j] = x[i] * (g - x[j] * d)
        z = x[i] * x[j] * g - dot(v, x)
        return [a + z for a in v]

    h = [I(0) for _ in x]
    S = [-IR * log(a) for a in x]
    for i, j in combinations(range(len(x)), 2):
        a, b = c.decompose.__globals__["empirical"](s[i] + s[j], "F")
        h = plus(h, deriv(a, i, j))
        S = plus(S, deriv(b, i, j))
    return minus(h, times(t, S)), h


D = {int(j.i): j for j in ledger()}


@lru_cache(None)
def point(k, i, dt):
    q = D[i]
    assert q.a == "F" and q.s in ("NKC", "NC", "LC")
    x = feed(i)
    T = temp(i) + dec(dt)
    p, h = (molecular if k == "study38" else empirical)(q.s, x, T)
    assert (
        max(abs(float(v.mid) - u) for v, u in zip(p, values(k, q, float(T.mid)))) < 1e-6
    )
    assert (
        max(abs(float(v.mid) - u) for v, u in zip(h, partial(k, q, float(T.mid))))
        < 0.0001
    )
    return T, p, h


def phi(t, b):
    return t * log(t / b) - (t - b)


def weights(k, j, g, cap, dt, offset, extra=()):
    q = D[j]
    a, b, _ = support(k, replace(q, t=q.t + offset), g, dt, extra)
    v = solve(a, b * cap)
    assert v.success
    y = np.maximum(-v.ineqlin.marginals, 0.0)
    return y / sum(y)


def actual(k, j, cap=100, dt=10, omit=(), pieces=1, extra=()):
    q = D[j]
    g = [
        i
        for i in D.values()
        if q.s == i.s and q.a == i.a and int(i.i) not in omit and i.source not in omit
    ]
    h = shift(q, dt)
    bounds = []
    for n in range(pieces):
        t0 = -h + 2 * h * n / pieces
        t1 = -h + 2 * h * (n + 1) / pieces
        B, p, H = point(k, j, t0)
        U = temp(j) + dec(t1)
        d = weights(k, j, g, cap, dt, n * 2 * h / pieces, extra)
        supp = [(int(i.i), shift(i, dt)) for i in g] + [
            (int(i.i), t - i.t) for i, t in extra
        ]
        v = [(dec(z), i, du) for z, (i, du) in zip(d, supp) if z > 1e-11]
        s = sum(z for z, i, du in v)
        A = I(0)
        P = [I(0) for _ in p]
        C = I(0)
        for z, i, du in v:
            T, a, _ = point(k, i, du)
            A += z * T / s
            P = plus(P, times(z / s, a))
            C += z / s * cap * phi(T, B)
        if A >= B:
            raise ArithmeticError((j, A, B))
        a0 = minus(plus(times(A / B, p), times(1 - A / B, H)), P)
        cp = cp_upper(q.s, feed(j), B, U) if k == "study38" else [I(0) for _ in p]
        assert min(cp) + cap > 0
        for i in range(len(p)):
            initial = a0[i] + C
            delta = (cap + cp[i]) * (U - B - A * log(U / B))
            lo = initial / (1 - A / B)
            hi = (initial + delta) / (1 - A / U)
            bounds.append(
                dict(
                    model=k,
                    i=j,
                    cap=cap,
                    allow=dt,
                    sub=n,
                    sub_count=pieces,
                    minT=down(B),
                    maxT=up(U),
                    meanT=up(A),
                    species=q.s[i],
                    CpMax=up(cp[i]),
                    left=up(lo),
                    right_bound=up(hi),
                    upper=max(up(lo), up(hi)),
                    proof=";".join(f"{i}@{du}={str(z.mid)}" for z, i, du in v),
                )
            )
    return bounds


def run():
    rows = []
    for k in MODELS:
        for j in [54, 55, 56, 57, 97, 100, 108, 109, 116, 750, 751]:
            for cap, dt in [(100, 10), (150, 10), (100, "wide"), (100, 12)]:
                try:
                    rows.extend(actual(k, j, cap, dt, pieces=4))
                except (ArithmeticError, AssertionError) as e:
                    print("check", k, j, cap, dt, repr(e))
                    raise
    v = pd.DataFrame(rows)
    v.to_csv(OUT / "window.csv", index=False)
    z = v.groupby(["model", "i", "cap", "allow"], as_index=False).upper.max()
    z.to_csv(OUT / "window_summary.csv", index=False)
    print(
        z[z.cap == 100]
        .pivot(index="i", columns=["model", "allow"], values="upper")
        .round(2)
    )


if __name__ == "__main__":
    run()

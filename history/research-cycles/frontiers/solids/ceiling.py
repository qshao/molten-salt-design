"""Liquid-independent constraints on an unassigned solid over multiple feeds."""

from support import (
    ledger,
    panel,
    groups,
    shift,
    values,
    solve,
    MODELS,
    OUT,
    c,
    R,
    np,
    pd,
)
from lc import HERE, brentq
from itertools import count, combinations, product
from functools import lru_cache
from multiprocessing import Pool
from heapq import heappush, heappop
from scipy.special import xlogy
import sys

sys.path.insert(0, str(HERE.parent / "theory"))
from pair_support import support as sharp, pure


def kld(w, a):
    return xlogy(w, w / a) + xlogy(1 - w, (1 - w) / (1 - a))


def move(a, b, w):
    if b < a:
        return move(1 - a, 1 - b, 1 - w)
    if w <= a or a == b:
        return 0.0
    if w < b:
        return kld(w, a)
    return w * np.log(b / a) + (1 - w) * np.log((1 - b) / (1 - a))


def feeds(j, g, dt):
    B = j.t - shift(j, dt)
    u = [i for i in g if i.t + shift(i, dt) < B - 1e-8]
    scale = np.array([R * 0.001 / (1 / (i.t + shift(i, dt)) - 1 / B) for i in u])
    return B, u, scale


def binary(b, a, scale):
    d = a - b
    if any(d == 0.0):
        return 0.0, b

    def margin(w, mask):
        return min(scale[h] * move(a[h], b, w) for h in np.where(mask)[0])

    if min(d) > 0:
        w = 0.0
    elif max(d) < 0:
        w = 1.0
    else:
        w = brentq(
            lambda v: margin(v, d < 0) - margin(v, d > 0), min(a), max(a), xtol=1e-14
        )
    return margin(w, np.ones(len(d), bool)), w


def local(A):
    A.shape[1]
    answer = solve(np.column_stack([-A, np.ones(len(A))]), np.zeros(len(A)))
    assert answer.success
    # convex combination of constraints with the LP dual, valid even with approximate inputs
    u = np.maximum(0.0, -answer.ineqlin.marginals)
    u /= u.sum()
    upper = max(u @ A)
    assert abs(upper - answer.x[-1]) < 1e-5
    return upper, answer.x[:-1], u


def maxmin(x, y, scale, atol=0.0001, iterations=1200, m=0.0):
    n = len(y)
    if any(np.array_equal(r, y) for r in x):
        return 0.0, 0.0, y, 0

    @lru_cache(None)
    def f(w):
        a = np.array(w)
        return scale * np.array(
            [(1 - m) * sharp(xi, y, a)[0] + m * (a @ np.log(y / xi)) for xi in x]
        )

    E = np.eye(n)
    queue = []
    lower = -np.inf
    best = None
    ticker = count()

    def val(w):
        return f(tuple(w))

    def update(v, z):
        nonlocal lower, best
        if z > lower:
            lower = z
            best = v

    def add(V):
        Y = np.array(list(map(val, V)))
        h = np.argmax(Y.min(axis=1))
        update(V[h], min(Y[h]))
        top, w, u = local(Y.T)
        if top > lower:
            a = w @ V
            update(a, min(val(a)))
        if top > lower:
            heappush(queue, (-top, next(ticker), V))

    add(E)
    for k in range(iterations):
        if not queue or -queue[0][0] - lower <= atol:
            break
        _, _, V = heappop(queue)
        i, j = max(
            combinations(range(n), 2),
            key=lambda ij: np.linalg.norm(V[ij[0]] - V[ij[1]]),
        )
        for p in [i, j]:
            v = V.copy()
            v[p] = (V[i] + V[j]) / 2
            add(v)
    upper = max(lower, -queue[0][0]) if queue else lower
    return upper, lower, best, k


def compute(j, g, dt, detail=False):
    B, u, scale = feeds(j, g, dt)
    record = dict(i=j.i, s=j.s + "-" + j.a, source=j.source, B=B, allow=dt, n=len(u))
    if not u:
        return dict(**record, bound=np.inf, study38=np.inf, SP=np.inf, pair=np.inf)
    x = np.array([i.x for i in u])
    y = np.array(j.x)
    if len(y) == 2:
        upper, w = binary(y[0], x[:, 0], scale)
        best = np.array([w, 1 - w])
        lower = upper
        it = 0
        at = np.array([move(r[0], y[0], w) for r in x]) * scale
    else:
        if detail:
            upper, lower, best, it = maxmin(x, y, scale, 0.000001, 5000)
        else:
            upper, lower, best, it = maxmin(x, y, scale)
        at = scale * np.array([sharp(r, y, best)[0] for r in x])
    # Single colder state, with an arbitrary solid, then the most restrictive such state.
    pair = scale * np.array([max(pure(r, y, h) for h in range(len(y))) for r in x])
    rr = {}
    fmt = lambda v: "/".join(f"{a:.7f}" for a in v)
    for k in MODELS:
        A = (
            np.stack([values(k, j, B) - values(k, i, B) for i in u])
            / (R * B)
            * scale[:, None]
        )
        F, z, v = local(A)
        rr.update(
            {
                k: F,
                k + "_w": fmt(z),
                k + "_ties": ";".join(
                    i.i + "=" + str(round(float(a), 8))
                    for a, i in zip(v, u)
                    if a > 1e-9
                ),
            }
        )
    return dict(
        **record,
        bound=upper,
        relaxed=lower,
        iterations=it,
        w=fmt(best),
        pair=pair.min(),
        pair_i=u[pair.argmin()].i,
        ties=" ".join(u[h].i for h in np.argsort(at)[: len(y)]),
        **rr,
    )


def one(args):
    dataset, g, dt = args
    return [dict(panel=dataset, **compute(j, g, dt)) for j in g]


def summarize(v):
    out = []
    for keys, g in v.groupby(["panel", "allow"]):
        for k in ["pair", "bound", "study38", "SP"]:
            for h in [1, 2, 5, 10, 15]:
                out.append(
                    dict(
                        panel=keys[0],
                        allow=keys[1],
                        test=k,
                        h=h,
                        n=len(g),
                        finite=sum(np.isfinite(g[k])),
                        fails=sum(g[k] < h),
                        extra=sum((g[k] < h) & (g.pair >= h)),
                        ids=" ".join(g[g[k] < h].i),
                    )
                )
    return pd.DataFrame(out)


def run():
    tasks = [
        (lab, g, dt)
        for lab, l in [("ledger", ledger()), ("table", panel())]
        for g in groups(l)
        for dt in (10, "wide", 5, 15)
    ]
    with Pool(3) as pool:
        results = pool.map(one, tasks)
    v = pd.DataFrame([p for r in results for p in r])
    v.to_csv(OUT / "ceiling.csv", index=False)
    f = summarize(v)
    f.to_csv(OUT / "ceiling_summary.csv", index=False)
    print(
        f[(f.panel == "ledger") & (f.allow == 10) & (f.test == "bound")].to_string(
            index=False
        )
    )
    n = v[(v.panel == "ledger") & (v.allow == 10)]
    print(
        n[n.bound < 15][
            ["i", "s", "n", "w", "pair", "bound", "study38", "SP", "iterations", "ties"]
        ]
        .round(5)
        .to_string(index=False)
    )
    print(v.iterations.max(), (v.bound - v.relaxed).max())


if __name__ == "__main__":
    run()

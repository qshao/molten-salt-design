"""Branch over one unknown crystal, enforce one liquid in the relaxation."""

from ceiling import (
    np,
    pd,
    ledger,
    OUT,
    maxmin,
    feeds,
    heappush,
    heappop,
    count,
    combinations,
    solve,
    sharp,
    MODELS,
    Pool,
)
from cones import Cones, Aff
from itertools import permutations
from scipy.special import logsumexp
from dataclasses import replace


def sample(j=750, omit=(), dt=10, replace15=None):
    Q = {int(i.i): i for i in ledger()}
    q = Q[j]
    if replace15 is not None:
        old = Q[15]
        Q[15] = replace(old, x=tuple(replace15[:3]), t=replace15[-1])
    g = [
        i
        for r, i in Q.items()
        if i.s == q.s and i.a == q.a and r not in omit and i.source not in omit
    ]
    B, u, scale = feeds(q, g, dt)
    return np.array([i.x for i in u]), np.array(q.x), scale, tuple(int(i.i) for i in u)


def conic(x, y, scale, m, V, dual=False):
    n = len(y)
    u = len(x)
    X = np.vstack((x, y))
    p = Cones()
    if len(V) == 1:
        t = [Aff(b=1.0)]
    else:
        t = p.vec(len(V))
        p.equal(sum(t) - 1.0)
        for a in t:
            p.ge(a)
    Z = []
    G = np.array([Aff() for _ in range(u)], dtype=object)
    for w, a in zip(V, t):
        # z_i = (p_hot-p_i - m*ln(y/x_i))/(1-m)
        z = np.array([p.vec(n) for _ in x] + [[Aff()] * n], dtype=object)
        Z.append(z)
        for i, j in permutations(range(u + 1), 2):
            p.logsum(z[i] - z[j], a, X[i])
        for i in range(u):
            G[i] += (1 - m) * (w @ z[i]) + m * (w @ np.log(y / x[i])) * a
    H = p.var()
    for b, v in zip(scale, G):
        p.ge(v - H / b)
    s = p.solve(-H, tol=2.0e-10)
    if not s.solved and s.primal_residual > 2.0e-7:
        raise ArithmeticError(s)
    if dual:
        return -s.obj, p.multipliers[-u:] / scale
    lam = np.array([a.val(s.x) for a in t])
    lam = np.maximum(lam, 0)
    w = lam @ V / lam.sum()
    L = np.array([[a.val(s.x) for a in row] for row in Z[0]])
    return -s.obj, w, L, s


def project(x, y, scale, m, w, L):
    """Blend with the strict log midpoint to recover feasible contacts."""
    X = np.vstack((x, y))
    C = 0.5 * np.log(y / X)

    def f(z):
        delta = np.log(X[:, None, :]) + z[:, None, :] - z[None, :, :]
        a = logsumexp(delta, axis=-1)
        np.fill_diagonal(a, -1.0)
        return a.max()

    assert f(C) < -1e-10
    u = 1.0
    if f(L) > -1e-13:
        a, b = 0.0, 1.0
        for _ in range(46):
            k = (a + b) / 2
            if f(C + k * (L - C)) < -1e-13:
                a = k
            else:
                b = k
        u = a
    z = C + u * (L - C)
    assert f(z) < 0
    gain = scale * (((1 - m) * z[:-1] + 2 * m * C[:-1]) @ w)
    return min(gain), z, 1 - u


def split(V):
    i, j = max(
        combinations(range(len(V)), 2),
        key=lambda ij: np.linalg.norm(V[ij[0]] - V[ij[1]]),
    )
    for p in [i, j]:
        v = V.copy()
        v[p] = (V[i] + V[j]) / 2
        yield v


def search(x, y, scale, m, eps=0.001, limit=100, save=False):
    a, b, w, k = maxmin(x, y, scale, m=m, atol=2.0e-6)
    best = -np.inf
    at = None
    queue = []
    history = []
    idx = count()

    def check(w):
        nonlocal best, at
        h, _, z, s = conic(x, y, scale, m, [w])
        v, z, r = project(x, y, scale, m, w, z)
        if v > best:
            best = v
            at = w

    def add(V):
        top, z, L, s = conic(x, y, scale, m, V)
        check(z)
        history.append([float(top), z.tolist(), V.tolist()])
        if top > best:
            heappush(queue, (-top, next(idx), V))

    check(w)
    if a > best + eps:
        add(np.eye(len(y)))
        for _ in range(limit):
            if not queue or -queue[0][0] < best + eps:
                break
            _, _, V = heappop(queue)
            for tri in split(V):
                add(tri)
    upper = min(a, -queue[0][0]) if queue else best
    if not history:
        upper = a
    assert upper > best - 1.0e-5, (upper, best)
    if save:
        return history
    fmt = lambda a: "/".join("%.7f" % x for x in a)
    return dict(
        m=m,
        lower=best,
        upper=max(best, upper),
        w=fmt(at),
        steps=len(history),
        pair_relax=a,
        wrel=fmt(w),
        gap=max(0.0, upper - best),
        saved=a - best,
    )


if __name__ == "__main__":
    for j in [750, 751]:
        x, y, scale, ids = sample(j)
        for m in [0.0, 0.2, 0.3, 0.5, 0.7, 0.9]:
            print(j, m, search(x, y, scale, m), flush=True)

"""Construct entropy flows on ordered pairs. The verifier does not import the solver."""

from joint import np, OUT, permutations, Cones, conic, sample, split, maxmin, sharp
import json


def flow(X, demand):
    n = X.shape[1]
    l = len(X)
    p = Cones()
    L = np.zeros(X.shape, dtype=object)
    cost = 0
    keys = []
    for i, j in permutations(range(l), 2):
        f = p.vec(n)
        t = sum(f)
        keys.append((i, j, f))
        L[i] += f
        L[j] -= f
        for w, x in zip(f, X[i]):
            d = p.var()
            p.exp(-d, w, t * x)
            cost += d
    for i in range(l - 1):
        for r, b in zip(L[i], demand[i]):
            p.equal(r - b)
    z = p.solve(cost, tol=5e-11)
    out = []
    for i, j, f in keys:
        w = np.maximum(0.0, [a.val(z.x) for a in f])
        if max(w) > 1e-9:
            out.append([i, j, w.tolist()])
    return out


def proof(x, y, s, m, V):
    val, t = conic(x, y, s, m, V, True)
    t = np.maximum(0.0, t)
    t /= sum(t)
    X = np.vstack((x, y))
    q = t * s
    dual = [flow(X, np.outer(q, w)) for w in V]
    return val, dict(t=t.tolist(), vertices=V.tolist(), dual=dual)


def feasible(x, y, scale, m):
    _, _, w, _ = maxmin(x, y, scale, m=m, atol=1e-7)
    ds = []
    for a in x:
        v = sharp(a, y, w)[1]
        ds.append(((1 - 1.0e-7) * v + 5.0e-8 * np.log(y / a)).tolist())
    return dict(w=w.tolist(), delta=ds)


def make(m=0.15, goal=19.0):
    x, y, s, ids = sample()

    def tree(V):
        z, d = proof(x, y, s, m, V)
        if z < goal - 0.01:
            return d
        return [tree(v) for v in split(V)]

    return dict(m=m, H=goal, ids=ids, tree=tree(np.eye(3)), pair=feasible(x, y, s, m))


if __name__ == "__main__":
    with (OUT / "flow.json").open("w") as f:
        json.dump([make(), make(0.2, 17.0), make(0.225, 15.0)], f)

"""Positive witnesses for the two-point molecular test at the first open size."""

from solute import Test, counts, inequalities, linprog, OUT, np, pd, limit
from check_solute import load, I, bounds, iv
from scipy.linalg import qr
from scipy.optimize import brentq
from itertools import permutations, product
from math import prod
import json
import sys


def candidate(v):
    test = Test(v.z, v.w, v.d, v.delta)
    A = inequalities(v.n, test, v.trial, v.trial, v.equal)
    m, k = counts(v.n, v.equal)
    L = len(k)
    eq = np.array([np.ones(L), A[0], A[3]])
    ub = np.vstack((A[[2, 5]], -np.eye(L)))
    r = linprog(
        np.r_[np.zeros(L), -1],
        A_ub=np.column_stack([ub, np.ones(L + 2)]),
        b_ub=np.zeros(L + 2),
        A_eq=np.column_stack([eq, np.zeros(3)]),
        b_eq=[1, 0, 0],
        bounds=(0, None),
    )
    assert r.success and r.x[-1] > 1e-9
    idx = qr(eq, pivoting=True)[-1][:3]
    return dict(
        job=int(v.job),
        log_shift=str(v.trial),
        unknown=[int(i) for i in idx],
        weights=[str(w) if j not in idx else None for j, w in enumerate(r.x[:-1])],
    )


def det(M):
    return sum(
        (-1) ** sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))
        * prod(M[i][p[i]] for i in range(3))
        for p in permutations(range(3))
    )


def certify(t, v):
    z, w, d, u = bounds(t)
    n = int(t["n"])
    j = I(v["log_shift"])
    assert u / w < j < u / z
    pairs = [
        (s, k)
        for s in range(n if t["equal"] == "True" else 1, n + 1)
        for k in range(s + 1)
    ]
    P = [I(x) if x is not None else None for x in v["weights"]]
    assert len(P) == len(pairs)
    M = [
        [I(1) for _ in pairs],
        [iv.exp(d * s) if k == 0 else I(0) for s, k in pairs],
        [iv.exp(k * j - s * u) for s, k in pairs],
    ]
    b = [1 - sum(v * a for v, a in zip(row, P) if a is not None) for row in M]
    mat = [[r[i] for i in v["unknown"]] for r in M]
    den = det(mat)
    assert abs(den) > 1e-15
    for m, i in enumerate(v["unknown"]):
        assert P[i] is None
        q = [
            [b[h] if a == m else rg for a, rg in enumerate(row)]
            for h, row in enumerate(mat)
        ]
        P[i] = det(q) / den
    assert all(v > 0 for v in P)
    assert all(abs(sum(a * b for a, b in zip(P, r)) - 1) < 1e-28 for r in M)

    def x(v):
        return sum(a * k for a, (m, k) in zip(v, pairs)) / sum(
            a * m for a, (m, k) in zip(v, pairs)
        )

    f = x(P)
    g = x([a * b for a, b in zip(P, M[2])])
    assert z < f < g < w
    # Pure solute normalization, numeric reconstruction of a partition function.
    d0 = float(d.mid)
    m, k = np.array(pairs).T
    p = np.array([float(a.mid) for a in P])

    def solute(y):
        return (p[k == m] @ np.exp(-k[k == m] * y)) - 1

    s = brentq(solute, -50, 0)
    a = p * np.exp(d0 * (m - k) - s * k)
    assert max(abs(a[k == m].sum() - 1.0), abs(a[k == 0].sum() - 1.0)) < 5e-11
    for dd, ds, xx in [(0.0, 0.0, f), (float(u.mid), float(j.mid), g)]:
        dist = a * np.exp(-(m - k) * (d0 + dd) + k * (s + ds - dd))
        assert abs(dist.sum() - 1) < 5e-11
        assert abs(dist @ k / (dist @ m) - float(xx.mid)) < 1e-12
    return dict(
        job=t["job"],
        H=t["H"],
        px=t["px"],
        dx=t["dx"],
        n=n,
        equal=t["equal"],
        slack1=float((f - z).a),
        slack2=float((w - g).a),
        minprob=min(p),
        solute_p=s,
    )


def run(replay):
    path = OUT / "solute_open.json"
    if not replay:
        a = pd.read_csv(OUT / "solute.csv")
        t = a[a.tested & (a.proof == 0)].groupby(["px", "dx", "H", "equal"]).head(1)
        keep = [candidate(v) for v in t.itertuples()]
        path.write_text(json.dumps(keep, separators=(",", ":")) + "\n")
    saved = load("solute")
    rows = load("solute_checked")
    z = pd.DataFrame(
        [certify(saved[d["job"]], d) for d in json.loads(path.read_text())]
    )
    for t in z.itertuples(index=False):
        all_n = {
            int(v["n"])
            for v in rows
            if (v["px"], v["dx"], v["H"], v["equal"]) == (t.px, t.dx, t.H, t.equal)
        }
        assert all_n == set(range(1, t.n))
    assert len(z) == 30
    z.to_csv(OUT / "solute_open.csv", index=False)
    print(z.pivot(index=["px", "dx", "H"], columns="equal", values="n"))
    print(z[["slack1", "slack2", "minprob"]].min())


if __name__ == "__main__":
    run("--verify" in sys.argv)

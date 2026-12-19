"""Directed interval test on whole LNK chloride simplex for both corrections."""

from itertools import combinations
from fractions import Fraction as F
from functools import lru_cache
from mpmath import iv
import numpy as np
from context42 import R, OUT, save, state_args, matrices, C1
from boxes42 import exact as Q, down
from direction42 import DIRECTION

iv.dps = 35
I = iv.mpf
rr = I(R)
d, k, eta, w, terms, chi = state_args("LNK", "Cl", "S")
assert eta == 1 / 6
K = [I(float(v)) for v in k]
D = [I(float(v)) - 5 for v in d]
C = matrices(C1, "LNK", "Cl")
J = list(combinations(range(3), 2))


@lru_cache(None)
def inputs(l, h):
    t = I([l, h])
    rt = rr * t
    out = {}
    for i, j in J:
        g = I(float(w[i, j])) / rt + I(float(chi[i, j]))
        for m, E, off in terms:
            a = I(float(E[i, j])) / rt
            z = I(float(off))
            g += I(float(m[i, j])) * (
                a / (1 + iv.exp(z)) - iv.ln((1 + iv.exp(a - z)) / (1 + iv.exp(-z)))
            )
        out[i, j] = g
    return out


def calc(x, l, h, thermal, sign=1):
    t = I([l, h])
    rt = rr * t
    A = inputs(l, h)
    tot = sum(v * z for v, z in zip(x, K))
    den = I([max(tot.a, min(K)), min(tot.b, max(K))])
    r = sum(v * z * y for v, z, y in zip(x, K, D)) / den
    q = [ki * (di - r) for ki, di in zip(K, D)]
    a = I(-8700) / (rr * (I(627.15) if thermal else t))
    ds = [sign, 0, -sign]
    f = 1 + sign * (x[0] - x[2])
    H = {}
    # h_ij = (e_i - e_j)^T H^E (e_i - e_j)/RT.
    for i, j in J:
        z = x[3 - i - j]
        v = -2 * A[i, j] - (q[i] - q[j]) ** 2 / (6 * rt * den)
        for m, n in J:
            u = int(m == i) - int(m == j)
            b = int(n == i) - int(n == j)
            c = I(float(C[m, n]))
            e = I(float(C[n, m]))
            v += (
                2
                * (
                    u * b * (x[m] * c + x[n] * e)
                    + (x[m] * b + x[n] * u) * (u * c + b * e)
                )
                / rt
            )
        H[i, j] = v + 2 * a * z * ((x[j] - x[i]) * (ds[i] - ds[j]) - f)
    return H


def check(p):
    thermal, l, h = p
    name = "smallS" if thermal else "smallH"
    queue = [(F(0), F(0), F(1))]
    accepted = 0
    area = F(0)
    mn1 = mn2 = 1.0e10
    depth = 0
    f = Q(".2")
    while queue:
        a, b, w = queue.pop()
        if a + b >= 1:
            continue
        x = [Q(u) + Q(w) * I([0, 1]) for u in (a, b)]
        c = max(0, 1 - a - b - 2 * w)
        x.append(Q(c) + Q(1 - a - b - c) * I([0, 1]))
        H = calc(x, l, h, thermal)
        u, v, z = H[0, 2], H[1, 2], H[0, 1]
        tr = sum(x[i] * x[j] * H[i, j] for i, j in J)
        det = x[0] * x[1] * x[2] * (u * v - ((u + v - z) / 2) ** 2)
        t = 2 * (1 - f) + tr
        d = (1 - f) ** 2 + (1 - f) * tr + det
        if t.a > 0 and d.a > 0:
            mn1 = min(mn1, down(t))
            mn2 = min(mn2, down(d))
            area += w * w * (F(1, 2) if a + b + w == 1 else 1)
            accepted += 1
            depth = max(depth, int(1 / w))
        elif w > F(1, 128):
            queue.extend(
                (a + i * w / 2, b + j * w / 2, w / 2)
                for i in range(2)
                for j in range(2)
            )
        else:
            return None
    assert area == F(1, 2)
    return dict(name=name, low=l, high=h, n=accepted, trace=mn1, det=mn2, depth=depth)


def task(p):
    s = check(p)
    if s:
        return [s]
    a, l, h = p
    assert h - l >= 2, p
    z = (l + h) // 2
    return task((a, l, z)) + task((a, z, h))


def main():
    import multiprocessing as mp

    cases = [(u, l, l + 50) for u in (True, False) for l in range(450, 1500, 50)]
    with mp.Pool(4) as p:
        rows = [v for q in p.map(task, cases, chunksize=1) for v in q]
    save(OUT / "directed_stability.csv", rows)
    print(len(rows), sum(q["n"] for q in rows))
    rng = np.random.default_rng(229)
    for i in range(80):
        x = rng.dirichlet([1] * 3)
        t = rng.uniform(450, 1500)
        for k in ["smallH", "smallS"]:
            a = calc(list(map(I, x)), t, t, k == "smallS")
            H = DIRECTION[k].state("LNK", "Cl", x, t).h / (R * t)
            for u, v in J:
                assert (
                    abs(float(a[u, v].mid) - (H[u, u] + H[v, v] - 2 * H[u, v])) < 1e-10
                )


if __name__ == "__main__":
    main()

"""A directional support test using all integer counts, with saved dual weights."""

import json
from functools import lru_cache
from itertools import product
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from equal import Pair, faces, grouped, trial, OUT
from check_equal import prepare, table, test, I, dec, exp, down, up, dot, minus, diff


def counts(n):
    return [(i, j, n - i - j) for i in range(n + 1) for j in range(n + 1 - i)]


def class_id(N, binary):
    if max(N) == sum(N):
        return list(N).index(sum(N))
    if not binary:
        return 3
    if min(N) == 0:
        return 3 + list(N).index(0)
    return 6


def structure(C, binary):
    return [
        (g, k)
        for g in range(7 if binary else 4)
        for k in (
            [-1]
            if g < 3
            else ([-1, 0, 1] if g == 6 or not binary else [-1, int(g == 3)])
        )
    ]


def system(C, binary):
    n = sum(C[0])
    return np.array(
        [
            [int(class_id(v, binary) == g) * (1 if k < 0 else v[k] / n) for v in C]
            for g, k in structure(C, binary)
        ]
    )


def constants(C, P, Q, binary):
    return [P[g] if k < 0 else Q[g][k] for g, k in structure(C, binary)]


class Direction:
    def __init__(self, o, n):
        self.o = o
        self.n = n
        self.C = counts(n)
        self.A = system(self.C, True)
        P, Q = grouped(o.p, o.x, n, *faces(o))
        self.b = np.asarray(constants(self.C, P, Q, True))
        self.x = o.x
        self.D = np.array(self.C) - n * o.y
        self.d = -o.p[0] - trial(o.s, o.U, "N")[1]

    def value(self, h):
        return self.d * (
            self.D[:, 0] * (1 + self.x[1] * h) / (1 - self.x[0]) + self.D[:, 1] * h
        )

    def solve(self, l, r):
        u, v = self.value(l), self.value(r)
        t = np.maximum(np.minimum(u, v), np.minimum(np.maximum(u, v), -1.0))
        c = np.minimum(t * np.exp(t), 1e4)
        s = linprog(
            c,
            A_eq=self.A,
            b_eq=self.b,
            method="highs-ds",
            options={
                "primal_feasibility_tolerance": 1e-10,
                "dual_feasibility_tolerance": 1e-10,
            },
        )
        if not s.success:
            raise ArithmeticError(s.message)
        return s.fun, s.eqlin.marginals

    def build(self, lo=-13.0, hi=7.0):
        rows = []
        stack = [(lo, hi)]
        while stack:
            l, r = stack.pop()
            v, L = self.solve(l, r)
            if v > 1.0e-5:
                rows.append([l, r, *L])
            elif r - l < 1e-8:
                raise ArithmeticError((l, r, v))
            else:
                m = (l + r) / 2
                stack.extend([(m, r), (l, m)])
        return rows


def check(rows):
    o = Pair()
    n = 15
    info = prepare(o)
    T, U, t, x, y, p, *_ = info
    upper = test(o, n, True, info)
    assert max(upper["upper_" + k] for k in ("K", "C", "KC", "NK")) < 0
    d = -p[0] - diff(o.s, U)[0]
    lo = [dot(y, p) / v - w for v, w in zip(y, p)]
    assert (lo[1] + p[2]) / d > -13 and (-p[1] - lo[2]) / d < 7
    P, Q = table(p, x, n, *info[-2:])
    C = counts(n)
    b = constants(C, P, Q, True)
    D = [[(z - n * v) for z, v in zip(row, y)] for row in C]
    coeff = [(d * r[0] / (1 - x[0]), d * (r[1] + r[0] * x[1] / (1 - x[0]))) for r in D]
    keys = structure(C, True)
    A = [
        [
            (j, I(1) if k < 0 else I(z[k]) / n)
            for j, (g, k) in enumerate(keys)
            if class_id(z, True) == g
        ]
        for z in C
    ]
    start = -13.0
    result = []
    for l, r, *L in rows:
        assert l == start and l < r
        start = r
        h = I([l, r])
        a = [I(w) for w in L]
        assert len(a) == len(b)
        penalty = 0.0
        for (u, v), terms in zip(coeff, A):
            z = u + h * v
            if z.a >= -1:
                z = z.a
            elif z.b <= -1:
                z = z.b
            else:
                z = I(-1)
            err = sum(a[j] * val for j, val in terms) - z * exp(z)
            penalty = max(penalty, up(err))
        margin = down(dot(b, a) - I(float(penalty)))
        assert margin > 0, (l, r, margin)
        result.append(dict(lo=l, hi=r, margin=margin, penalty=penalty))
    assert start == 7.0
    return pd.DataFrame(result)


def run():
    proof = Direction(Pair(), 15).build()
    p = OUT / "directions.json"
    p.write_text(json.dumps(proof, indent=1) + "\n")
    r = check(json.loads(p.read_text()))
    r.to_csv(OUT / "directions.csv", index=False)
    print(len(r), r.margin.min(), r.penalty.max(), r.nsmallest(1, "margin"))


if __name__ == "__main__":
    run()

"""Joint assay, pixel, unknown partial Hmix and binary temperature uncertainty."""

from dataclasses import dataclass
from itertools import product
import numpy as np
from scipy.optimize import linprog
from heat_box import (
    Bounded,
    Mixture,
    OUT,
    pd,
    json,
    I,
    up,
    down,
    feed,
    temp,
    exp,
    log,
    hull,
    plus,
    minus,
    central,
)
from equal_uncertainty import assay, plotted, box, dec, dot, relative, lines


@dataclass(frozen=True)
class Stress(Bounded):
    lo: float = -10
    hi: float = 10
    rad: int = 10
    px: int = 2
    shift: float = 0.005
    edge_shift: float = 0.005

    def blocks(self):
        x, y, p, d, C, A, ix, b = super().blocks()
        # Relax each uncertain binary composition independently in its moment.
        # Unknown x multiplies each m. Relax x independently over its vertices.
        X = assay(self.shift)
        Y = plotted(self.px, True)
        L = []
        J = []
        for j, row in zip(ix, A):
            m = sum(C[j])
            parts = []
            for k in range(6, len(row), 2):
                w, q = row[k : k + 2]
                err = w * m * dec(self.edge_shift)
                parts.append(
                    [[w, q]]
                    if not self.edge_shift or w == 0
                    else [[w, q - err], [w, q + err]]
                )
            for u in product(*parts):
                suffix = row[3:6] + sum(u, [])
                for z in X:
                    L.append([I(1), C[j][0] - m * z[0], C[j][1] - m * z[1]] + suffix)
                    J.append(j)
        return box(X), box(Y), p, d, C, L, np.array(J), b


class Centered(Mixture):
    def __init__(self, o):
        super().__init__(o)
        X = assay(o.shift)
        Y = plotted(o.px, True)
        self.m = np.sum(self.C, axis=1)
        self._cert = []
        self._coeff = []
        for k in range(3):
            i = next(a for a in range(3) if a != k)
            d = self.d[k]
            tm = [(d * a, d * c) for a, c in lines(k, X, Y)]
            # q and u are the intercept and slope of d[(N-m y).v].
            pairs = list(product(X, Y))
            first = [(d / (1 - x[k]), x[i], y[k], y[i]) for x, y in pairs]
            ar = []
            fr = []
            for v, m in zip(self.C, self.m.tolist()):
                q = [(v[k] - m * l) * g for g, xi, l, r in first]
                u = [z * xi + d * (v[i] - m * r) for z, (g, xi, l, r) in zip(q, first)]
                a = hull(q)
                b = hull(u)
                ar.append((a, b))
                fr.append([down(a), up(a), down(b), up(b)])
            self._cert.append((tm, ar))
            self._coeff.append((np.array([central(z) for z in tm]), np.array(fr).T))

    def lp(self, k, l, h):
        W, (t, u, q, r) = self._coeff[k]
        B = max(np.max(W @ [1, l]), np.max(W @ [1, h]))
        if B < -1e-12:
            return 1.0, []
        B = max(0.0, B)
        z = t + np.minimum(q * l, np.minimum(q * h, np.minimum(r * l, r * h)))
        w = u + np.maximum(np.maximum(q * l, q * h), np.maximum(r * l, r * h))
        s = (self.o.n - self.m) * B
        cost = (
            np.where(
                w < 0,
                w * np.expm1(np.minimum(w, 0.0)),
                np.where(z >= s, z * np.expm1(np.minimum(15.0, z - s)), -s * s / 4),
            )
            - self.m * B
        )
        res = linprog(
            -self.goal,
            A_ub=self.B,
            b_ub=np.minimum(cost[self.ix], 1e4),
            bounds=(-1e4, 1e4),
            method="highs-ds",
            options={
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        if not res.success:
            raise ArithmeticError(res.message)
        return -res.fun, res.x.tolist()

    def verify(self, proof):
        res = []
        for k in range(3):
            start, stop = self.limits[k]
            base, terms = self._cert[k]
            for _, l, h, *w in [r for r in proof if r[0] == k]:
                assert l == start and l < h
                start = h
                domain = I([l, h])
                B = hull([a + c * domain for a, c in base]).b
                if not w:
                    assert B < 0
                    res.append(dict(k=k, l=l, h=h, margin=down(-B), kind="order"))
                    continue
                B = max(B, I(0))
                W = [I(v) for v in w]
                assert len(W) == len(self.b)
                cost = []
                for (t, u), v in zip(terms, self.C):
                    z = t + u * domain
                    m = sum(v)
                    s = B * (self.o.n - m)
                    if z.b < 0:
                        gain = z.b * (exp(z.b) - 1)
                    elif z.a >= s:
                        gain = z.a * (exp(z.a - s) - 1)
                    else:
                        gain = -s * s / 4
                    cost.append(gain - m * B)
                slack = max(up(dot(r, W) - cost[j]) for r, j in zip(self.A, self.ix))
                value = down(dot(self.b, W) - I(float(max(slack, 0.0))))
                assert value > 0, (self.o, k, l, h, slack, value)
                res.append(
                    dict(k=k, l=l, h=h, margin=value, kind="dual", residual=slack)
                )
            assert start == stop
        return pd.DataFrame(res)


def scan():
    for energy in (0, 2000, 5000, 8000, 10000):
        for n in range(8, 1, -1):
            o = Stress(n=n, energy=energy)
            a = Centered(o)
            proof, fail = a.generate()
            print(energy, n, len(proof or []), fail, flush=True)
            if proof:
                break


if __name__ == "__main__":
    scan()

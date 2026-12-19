"""Outer LP approximation to the least possible global curvature spread.

All rows are linear and remain necessary even if the cutting planes are stopped
early. The relaxation is parameterized by one low-sided crystal interval at 750.
"""

from dataclasses import dataclass
from itertools import permutations
import numpy as np
from scipy.special import xlogy, softmax, rel_entr
from scipy.optimize import linprog
from base import (
    OUT,
    DATA,
    X,
    base,
    coexist,
    anchor,
    R,
    d,
    trial,
    allsolid,
    solid_u,
    N,
    groups,
    vertices,
)
from problem import binG, Case
from total import limit, scalar_edge
from pair_support import support


def KL(x, y):
    return rel_entr(x, y).sum()


def low_tangent(s, key, T, u, mid):
    w, b = trial(s, T, key, u)
    if mid is None:
        return w, b
    return w, b + KL(np.array([u, 1 - u]), np.array([mid, 1 - mid]))


@dataclass
class Inequality:
    row: np.ndarray
    rhs: float
    label: tuple


class Spread:
    """Unknowns are q_i/m with q_i tangent corrections, t=1/m and k=M/m."""

    def __init__(
        self,
        ids=(15, 749, 750, 751, 752, 753, 754),
        ref=None,
        model="study38",
        radius=10,
        temp=None,
        parts=5,
        edges=8,
        lowid=750,
        analytic=True,
    ):
        self.ids = tuple(ids)
        s = DATA[ids[0]].s
        self.s = s
        self.model = model
        self.a = anchor[s]
        self.temp = DATA[self.a].t if temp is None else temp
        self.U = DATA[751 if s == N else 737].t - 10 if ref is None else ref
        self.radius = radius
        self.lowid = lowid
        unk = [i for i in ids if i != self.a]
        self.n = 3 * len(unk) + 2
        E = np.eye(self.n)
        self.t = E[-2]
        self.k = E[-1]
        self.Q = {i: E[3 * j : 3 * j + 3] for j, i in enumerate(unk)}
        self.P = {i: self.Q[i] + np.outer(base(i, self.U, model), self.t) for i in unk}
        self.Q[self.a] = np.outer(
            coexist(s, self.temp) - base(self.a, self.temp, model), self.t
        )
        self.P[self.a] = self.Q[self.a] + np.outer(base(self.a, self.U, model), self.t)
        self.rows = []
        self.highs = []
        self.edges = []
        self.add(-self.t, -1, ("tmin",))
        self.add(self.t - self.k, 0, ("tmax",))
        # Binary ideal singularities force m<=1<=M.
        for i in self.ids:
            for j in self.ids:
                if i != j:
                    self.cross(i, j, X(i))
                    self.cross(i, j, X(j))
            for omit in range(3):
                for u in np.linspace(0.0, 1.0, edges + 1):
                    self.edge(i, omit, u)
            if i == self.a:
                continue
            for key, cap, _, _ in allsolid(s, DATA[i].t + radius):
                if cap == 0:
                    self.high(i, key, 0.0)
                else:
                    for u in np.linspace(0.0, cap, parts + 1):
                        self.high(i, key, u)
        if analytic:
            self.direct()

    def add(self, row, rhs, label):
        self.rows.append(Inequality(row, rhs, label))

    def cross(self, i, j, y):
        self.add(
            y @ (self.P[j] - self.P[i]) - self.k * KL(y, X(i)),
            -KL(y, X(j)),
            ("cross", i, j, *y),
        )

    def edge(self, i, omit, u):
        pair = self.s.replace(self.s[omit], "")
        y = np.insert([u, 1 - u], omit, 0)
        val = binG(pair, self.U, float(u), self.model)
        row = y @ self.P[i] - self.t * val
        d = KL(y, X(i))
        self.add(row, -d, ("edge", i, omit, 1, u))
        self.add(-row - self.k * d, 0.0, ("edge", i, omit, -1, u))

    def high(self, i, key, u):
        T = DATA[i].t + self.radius
        w, b = trial(self.s, T, key, u)
        self.add(
            w @ self.Q[i] + self.t * (b + w @ base(i, T, self.model)),
            0.0,
            ("high", i, key, u),
        )

    def low(self, i, key, u, mid=None):
        T = DATA[i].t - self.radius
        w, b = low_tangent(self.s, key, T, u, mid)
        return Inequality(
            -w @ self.Q[i] - self.t * (b + w @ base(i, T, self.model)),
            0.0,
            ("low", i, key, u, mid),
        )

    def direct(self):
        # If the lower surviving crystal in 751 is unspecified, each endpoint
        # provides an affine lower bound on k with slope Q/S. Check dominance
        # over t>=1 before adding the universally weakest line.
        assert self.s == N and 751 in self.ids and 15 in self.ids
        L = self.temp
        U = DATA[751].t - self.radius
        assert U == self.U
        v = base(15, L, self.model) - base(15, U, self.model) + d(N, L) - d(N, U)
        x, y = X(15), X(751)
        tests = []
        for key, w, H in vertices(N):
            q = w @ v - H * (1 / L - 1 / U) / R
            S = support(x, y, w)[0]
            tests.append((q / S, 1 - w @ np.log(y / x) / S))
        a, b = tests[0]
        assert all(z >= a and z + c >= a + b for z, c in tests)
        self.add(a * self.t - self.k, -b, ("direct",))

    def extras(self, key, lo, hi):
        i = self.lowid
        if hi == lo:
            return [self.low(i, key, lo)]
        mid = (lo + hi) / 2
        return [self.low(i, key, u, mid) for u in [lo, hi]]

    def solve(self, additional=(), verbose=False, tol=1e-9, maxiter=60, prune=False):
        for step in range(maxiter):
            rows = self.rows + list(additional)
            A = np.stack([r.row for r in rows])
            b = np.array([r.rhs for r in rows])
            res = linprog(
                self.k,
                A_ub=A,
                b_ub=b,
                bounds=(None, None),
                method="highs-ds",
                options=dict(
                    dual_feasibility_tolerance=1e-10, primal_feasibility_tolerance=1e-10
                ),
            )
            if not res.success:
                self.error = res.message
                return None
            v = res.x
            t = self.t @ v
            k = self.k @ v
            self.x = v
            self.m = 1 / t
            self.M = k / t
            self.cap = k
            self.dual = [(w, r) for w, r in zip(-res.ineqlin.marginals, rows) if w > 0]
            assert abs(res.fun - res.ineqlin.marginals @ b) < 1e-5
            if prune:
                self.rows = [
                    r for w, r in self.dual if all(r is not a for a in additional)
                ]
            before = len(self.rows)
            self.separate(v, t, k, tol)
            if verbose:
                print(step, k, self.m, self.M, len(self.rows) - before)
            if before == len(self.rows):
                break
        self.steps = step + 1
        return k

    def separate(self, v, t, k, tol):
        for i, j in permutations(self.ids, 2):
            dv = (self.P[j] - self.P[i]) @ v
            z = softmax((dv + k * np.log(X(i)) - np.log(X(j))) / (k - 1))
            if z @ dv > k * KL(z, X(i)) - KL(z, X(j)) + tol:
                self.cross(i, j, z)
        for i in self.ids:
            if i == self.a:
                continue
            T = DATA[i].t + self.radius
            mu = base(i, T, self.model) + (self.Q[i] @ v) / t
            for key, cap, _, _ in allsolid(self.s, T):
                if cap:
                    u = solid_u(self.s, T, key, mu)
                    w, b = trial(self.s, T, key, u)
                    if w @ mu + b > tol / t:
                        self.high(i, key, u)
        # Edge support refinements via a short grid, then exact when needed.
        if self.model == "study38":
            for i in [self.a, self.lowid]:
                o = Case(
                    self.ids, model=self.model, t0=self.U, floor=self.m, bound=self.M
                )
                for omit in range(3):
                    for side in [1, -1]:
                        u, lb, loss = scalar_edge(o, i, self.Q[i] @ v / t, omit, side)
                        if loss < -tol / t:
                            self.edge(i, omit, u)

    def report(self):
        print(self.m, self.M, self.cap, self.steps)
        for w, r in sorted(self.dual, key=lambda v: -v[0]):
            print(
                f"{w:.6g}",
                r.label[:3],
                np.round(r.label[3:], 6)
                if len(r.label) > 3 and None not in r.label[3:]
                else "",
            )


if __name__ == "__main__":
    for key, u in [("NK", 0.025), ("KC", 0.135), ("N", 0.0)]:
        s = Spread()
        val = s.solve(s.extras(key, u, u))
        if val is not None:
            s.report()
        else:
            print(s.error)

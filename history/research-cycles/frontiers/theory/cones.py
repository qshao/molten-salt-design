"""Tiny affine builder for entropy-perspective inequalities. No modeling DSL dependency."""

from dataclasses import dataclass
import clarabel as cl
import numpy as np
from scipy.sparse import csc_matrix, coo_matrix


class Aff:
    __slots__ = ("terms", "b")

    def __init__(self, terms=None, b=0.0):
        self.terms = terms if terms is not None else {}
        self.b = float(b)

    def __add__(self, other):
        if not isinstance(other, Aff):
            return Aff(self.terms, self.b + other)
        c = self.terms.copy()
        for i, w in other.terms.items():
            c[i] = c.get(i, 0) + w
        return Aff(c, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return self * (-1.0)

    def __mul__(self, scale):
        if not np.isscalar(scale):
            return NotImplemented
        return Aff({i: w * scale for i, w in self.terms.items()}, self.b * scale)

    __rmul__ = __mul__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __truediv__(self, other):
        return self * (1 / other)

    def val(self, x):
        return self.b + sum(w * x[i] for i, w in self.terms.items())

    def __repr__(self):
        return f"Aff({self.terms}, {self.b})"


def affine(a):
    return a if isinstance(a, Aff) else Aff(b=a)


def evaluate(a, x):
    return affine(a).val(x)


@dataclass
class Answer:
    status: str
    x: np.ndarray
    obj: float
    dual: float
    primal_residual: float
    dual_residual: float
    time: float
    iterations: int

    @property
    def solved(self):
        return self.status in ("Solved", "AlmostSolved")


class Cones:
    def __init__(self):
        self.n = 0
        self.eq = []
        self.linear = []
        self.exps = []
        self.names = []
        self.label = ""
        self.quad = {}

    def var(self):
        self.n += 1
        return Aff({self.n - 1: 1.0})

    def vec(self, n=3):
        return np.array([self.var() for _ in range(n)], dtype=object)

    def equal(self, z):
        self.eq.append(affine(z))

    def ge(self, z):
        self.linear.append(affine(z))
        self.names.append(self.label)

    def exp(self, x, t, z):
        self.exps.append(tuple(map(affine, (x, t, z))))

    def logsum(self, xs, t=1.0, weights=None, budget=None):
        # sum w exp(x/t) <= budget/t, closed perspective interpretation at zero.
        if weights is None:
            weights = np.ones(len(xs))
        if budget is None:
            budget = t
        aux = self.vec(len(xs))
        self.ge(budget - weights @ aux)
        for x, z in zip(xs, aux):
            self.exp(x, t, z)

    def square(self, expr, scale):
        expr = affine(expr)
        assert expr.b == 0 and scale >= 0
        for i, w in expr.terms.items():
            for j, v in expr.terms.items():
                if i <= j:
                    self.quad[i, j] = self.quad.get((i, j), 0) + 2 * scale * w * v

    def solve(self, objective, tol=2e-9, verbose=False, limit=200):
        obj = affine(objective)
        q = np.zeros(self.n)
        for i, w in obj.terms.items():
            q[i] = w
        rows = [*self.eq, *self.linear]
        cones = []
        if self.eq:
            cones.append(cl.ZeroConeT(len(self.eq)))
        if self.linear:
            cones.append(cl.NonnegativeConeT(len(self.linear)))
        for v in self.exps:
            rows.extend(v)
            cones.append(cl.ExponentialConeT())
        I = []
        J = []
        A = []
        for i, row in enumerate(rows):
            for j, w in row.terms.items():
                if w:
                    I.append(i)
                    J.append(j)
                    A.append(-w)
        A = coo_matrix((A, (I, J)), shape=(len(rows), self.n)).tocsc()
        b = np.array([r.b for r in rows])
        if self.quad:
            i, j = zip(*self.quad)
            P = coo_matrix(
                (list(self.quad.values()), (i, j)), shape=(self.n, self.n)
            ).tocsc()
        else:
            P = csc_matrix((self.n, self.n))
        cfg = cl.DefaultSettings()
        cfg.verbose = verbose
        cfg.tol_feas = cfg.tol_gap_abs = cfg.tol_gap_rel = tol
        cfg.max_threads = 1
        cfg.max_iter = limit
        solver = cl.DefaultSolver(P, q, A, b, cones, cfg)
        sol = solver.solve()
        self.multipliers = np.array(
            sol.z[len(self.eq) : len(self.eq) + len(self.linear)]
        )
        return Answer(
            str(sol.status),
            np.array(sol.x),
            sol.obj_val + obj.b,
            sol.obj_val_dual + obj.b,
            sol.r_prim,
            sol.r_dual,
            sol.solve_time,
            sol.iterations,
        )


if __name__ == "__main__":
    prob = Cones()
    a, b = prob.vec(2)
    prob.logsum([a, b], 1.0, np.array([0.3, 0.7]))
    r = prob.solve(-0.6 * a - 0.4 * b)
    print(r)
    assert r.solved and abs(r.obj + 0.6 * np.log(2) + 0.4 * np.log(0.4 / 0.7)) < 1e-7
    c = Cones()
    t = c.var()
    c.logsum([0.2, -0.21], t, np.array([0.3, 0.7]))
    r = c.solve(t)
    print(r)
    assert abs(np.array([0.3, 0.7]) @ np.exp(np.array([0.2, -0.21]) / r.obj) - 1) < 1e-7

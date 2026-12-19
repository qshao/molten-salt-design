"""Cone representation of bounded curvature variation. Search only."""

import numpy as np
import clarabel as cl
from dataclasses import dataclass
from math import sqrt
from scipy.sparse import csc_matrix, coo_matrix
from .data import require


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


class SOC(Cones):
    def __init__(self):
        super().__init__()
        self.soc = []

    def rotated(self, x, y, *z):
        """x y >= ||z||^2, x,y >= 0."""
        self.soc.append(tuple(map(affine, [x + y, x - y, *[2 * a for a in z]])))

    def bounded(self, L, A, B, C):
        # Signed capacity L is the ceiling on this half-shift, not the density mass.
        for a, b, d in ((A, B, C), (L - A, L / 2 - B, L / 3 - C)):
            w = self.var()
            self.rotated(w, L, a)
            self.rotated(a, d, b, w / sqrt(12))

    def solve(self, objective=0.0, tol=1e-9, verbose=False):
        obj = affine(objective)
        q = np.zeros(self.n)
        for i, w in obj.terms.items():
            q[i] = w
        rows = [*self.eq, *self.linear]
        shapes = []
        if self.eq:
            shapes.append(cl.ZeroConeT(len(self.eq)))
        if self.linear:
            shapes.append(cl.NonnegativeConeT(len(self.linear)))
        for r in self.soc:
            rows.extend(r)
            shapes.append(cl.SecondOrderConeT(len(r)))
        row = []
        col = []
        data = []
        for i, r in enumerate(rows):
            for j, v in r.terms.items():
                if v != 0:
                    row.append(i)
                    col.append(j)
                    data.append(-v)
        A = coo_matrix((data, (row, col)), shape=(len(rows), self.n)).tocsc()
        b = np.array([r.b for r in rows])
        P = csc_matrix((self.n, self.n))
        cfg = cl.DefaultSettings()
        cfg.max_threads = 1
        cfg.verbose = verbose
        cfg.tol_feas = cfg.tol_gap_abs = cfg.tol_gap_rel = tol
        cfg.max_iter = 250
        z = cl.DefaultSolver(P, q, A, b, shapes, cfg).solve()
        self.multipliers = np.array(z.z[len(self.eq) : len(self.eq) + len(self.linear)])
        return Answer(
            str(z.status),
            np.array(z.x),
            z.obj_val + obj.b,
            z.obj_val_dual + obj.b,
            z.r_prim,
            z.r_dual,
            z.solve_time,
            z.iterations,
        )


class Field:
    def __init__(self, o, points, L=None):
        self.owner = o
        self.p = np.unique([0.0, *points, 1.0])
        require(
            self.p[0] == 0 and self.p[-1] == 1,
            "failed self.p[0] == 0 and self.p[-1] == 1",
        )
        self.axis = {u: i for i, u in enumerate(self.p)}
        n = len(self.p)
        self.L = o.var() if L is None else float(L)
        o.ge(self.L)
        self.k = o.vec(n)
        self.pa = o.vec(n)
        self.pb = o.vec(n)
        o.equal(self.pb[0])
        o.equal(self.pa[-1])
        self.mom = []
        for i, (x, h) in enumerate(zip(self.p, np.diff(self.p))):
            A, B, C = o.vec()
            self.mom.append((A, B, C))
            o.bounded(self.L, A, B, C)
            u, v, w = 2 * A - self.L, 2 * B - self.L / 2, 2 * C - self.L / 3
            # integral of k dt and t k dt over normalized interval
            m = self.k[i] + h * (u - v)
            b = self.k[i] / 2 + h * (u - w) / 2
            o.equal(self.k[i + 1] - self.k[i] - h * u)
            o.equal(self.pa[i + 1] - self.pa[i] - h * ((1 - x) * m - h * b))
            o.equal(self.pb[i + 1] - self.pb[i] + h * (x * m + h * b))

    def value(self, x, s):
        i = self.axis[x]
        return self.pa[i] * s + self.pb[i] * (1 - s)


class Liquid(SOC, Field):
    def __init__(self, points, L=None):
        SOC.__init__(self)
        Field.__init__(self, self, points, L)

    def apply(self, ineq):
        for v in ineq:
            self.ge(v.b - v.sign * self.value(v.x, v.s))

    def check(self, vec):
        err = max(abs(q.val(vec)) for q in self.eq)
        slack = min(q.val(vec) for q in self.linear)
        cone = min(
            r[0].val(vec) - np.linalg.norm([v.val(vec) for v in r[1:]])
            for r in self.soc
        )
        return max(err, -slack, -cone)


def consistent(ineq, tol=1e-9):
    o = Liquid([w.x for w in ineq])
    o.apply(ineq)
    result = o.solve(o.L, tol)
    return o, result

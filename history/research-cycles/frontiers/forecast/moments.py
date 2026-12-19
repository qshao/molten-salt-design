"""Finite cone representation of bounded third derivative between arbitrary binary contacts."""

from local import HERE, R, np, pd, OUT, contact, SIMPLE, listing
import sys

sys.path.insert(0, str(HERE.parent / "theory"))
from cones import Aff, affine, evaluate, cl, coo_matrix, csc_matrix, Answer, Cones
from math import sqrt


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
        assert self.p[0] == 0 and self.p[-1] == 1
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


def arcs(A, B, C, L=1):
    """Construct a weighted average of two interval bang-bang densities."""
    if L == 0.0:
        return [(0.0, 1.0, 0.0)]
    E = A / L
    if E <= 1.0e-13 or E >= 1 - 1e-13:
        return [(0.0, 1.0, A)]
    lo = B / A - E / 2
    m = (L / 2 - B) / (L - A) - (1 - E) / 2
    a = B * B / A + A * E * E / 12
    b = L / 3 - (L / 2 - B) ** 2 / (L - A) - (L - A) * (1 - E) ** 2 / 12
    w = np.clip((C - a) / (b - a), 0.0, 1.0) if b - a > 1.0e-13 * L else 0.0
    f = np.clip([0.0, m, m + 1 - E, lo, lo + E, 1.0], 0.0, 1.0)
    z = sorted(set(f))
    knots = []
    for left, right in zip(z, z[1:]):
        t = (left + right) / 2
        v = L * ((1 - w) * (lo < t < lo + E) + w * (not m < t < m + 1 - E))
        knots.append((left, right, v))
    return knots


def check_arcs(ar):
    return np.array([sum(w * (b**j - a**j) / j for a, b, w in ar) for j in (1, 2, 3)])


def trial():
    rng = np.random.default_rng(2037)
    results = []
    for i in range(1000):
        L = 10 ** rng.uniform(-2.0, 2.0)
        x = np.r_[0.0, np.sort(rng.uniform(size=5)), 1.0]
        y = rng.uniform(0, L, len(x) - 1)
        z = check_arcs(list(zip(x, x[1:], y)))
        rec = arcs(*z, L)
        er = np.max(abs(check_arcs(rec) - z)) / L
        assert er < 1e-10
        results.append(dict(trial=i, err=er, n=len(rec)))
    pd.DataFrame(results).to_csv(OUT / "arcs.csv", index=False)
    print("1000 moment checks", max(r["err"] for r in results))
    for sign in (1, -1):
        for s in (0.0, 0.1, 0.5, 0.9, 1.0):
            o = SOC()
            A, B, C = o.vec()
            o.bounded(1.0, A, B, C)
            o.equal(A - s)
            o.equal(B - s * 0.5)
            r = o.solve(sign * C)
            ref = (
                (s / 4 + s**3 / 12)
                if sign == 1
                else (1 / 3 - (1 - s) / 4 - (1 - s) ** 3 / 12)
            )
            assert abs(r.obj - sign * ref) < 1e-7, (r, ref)
            o.ge(sign * ref - sign * C - 0.001)
            assert "Infeasible" in o.solve().status


if __name__ == "__main__":
    trial()

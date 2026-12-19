"""Only necessary inequalities on two moments of the liquid curvature.

This LP is a relaxation. Its variables are neither fitted parameters nor an
approximate Gibbs model. An LP solution need not define any Gibbs model.
"""

from math import log
from functools import lru_cache
from dataclasses import dataclass
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog, brentq
from context42 import DATA, IDS, R
from nacl42 import archived, crystals
from chloride_source42 import figure

T0 = 1138.15
idx = tuple(i for i in IDS if DATA[i].s == "NR" and DATA[i].a == "Cl")


def heat(c):
    return np.array([(1 - c) ** 2 * (-3222 - 670 * c), c * c * (-3557 + 670 * (1 - c))])


@dataclass(frozen=True)
class Test:
    panel: str = "both"
    activity: int = -1
    solid: str = "current"
    anchor: str = "both"
    m: float = 0.2
    M: float = 2.0
    dh: float = 0.0
    eps: float = 10.0
    mesh: int = 100
    extra: float = 0.0
    skip: int = -1
    width: float = 0.0
    flip: int = 0


def inputs(q):
    liq = []
    act = []
    for i in idx:
        if i == q.skip:
            continue
        if (
            q.panel == "none"
            or (q.panel == "1970" and i > 513)
            or (q.panel == "2022" and i <= 513)
        ):
            continue
        if q.panel == "comb" and i <= 513 and i != 513:
            continue
        if i == 513 and q.anchor == "omit":
            continue
        d = DATA[i]
        c = float(d.x[0])
        branches = [int(c < 0.44)]
        if i == 513:
            branches = {"both": [0, 1], "a": [0], "b": [1]}[q.anchor]
        if i in (665, 666) and ((q.flip >> (i - 665)) & 1):
            branches = [1 - branches[0]]
        liq.append((i, c, d.t, branches))
    if q.activity >= 0:
        for k in figure(9):
            if q.skip == -10 - k["symbol"]:
                continue
            dx = q.activity * k["dx_pixel"]
            dy = -q.activity * k["dy_pixel"] + q.extra
            # Monotonicity implies ln a at c-dx <= ln a_obs(max).
            # At c+dx it is >= ln a_obs(min).
            act.append(
                (k["x"] - dx, k["x"] + dx, log(k["value"] - dy), log(k["value"] + dy))
            )
    return liq, act


class Matrix:
    def __init__(self, size, bounds):
        self.i = []
        self.j = []
        self.v = []
        self.b = []
        self.n = size
        self.bounds = bounds
        self.names = []

    def row(self, pairs, rhs, name):
        for k, c in pairs:
            self.i.append(len(self.b))
            self.j.append(k)
            self.v.append(c)
        self.b.append(rhs)
        self.names.append(name)

    def mat(self):
        return coo_matrix(
            (self.v, (self.i, self.j)), shape=(len(self.b), self.n)
        ).tocsr()

    def solve(self, goal=None):
        c = np.zeros(self.n)
        if goal is None:
            c[-1] = 1
        else:
            for k, v in goal:
                c[k] += v
        return linprog(
            c,
            A_ub=self.mat(),
            b_ub=self.b,
            bounds=self.bounds,
            method="highs",
            options={
                "primal_feasibility_tolerance": 1e-8,
                "dual_feasibility_tolerance": 1e-8,
            },
        )


@lru_cache(None)
def host(d, temperature, solid, j):
    if solid == "pure":
        return 0.0

    def v(x):
        p = [x, d] if j == 0 else [d, x]
        return crystals(p, temperature, solid)[0][j]

    return brentq(v, -1.0e5, 1.0e5)


def offset(c, t):
    return (archived(t) + heat(c) * (1 - t / T0)) / (R * t)


def limits(c, t, q):
    w = q.dh * abs(1 / t - 1 / T0) / R
    a = offset(c, t)
    u = np.log([c, 1 - c])
    return q.M * u + a - w, q.m * u + a + w


def model(q):
    liq, act = inputs(q)
    # At 0 and 1 one integral diverges. That moment is never needed.
    x = sorted(
        {
            round(v, 13)
            for v in [
                *np.linspace(0, 1, q.mesh + 1),
                *[c for _, c, _, _ in liq],
                *[v for r in act for v in r[:2]],
            ]
        }
    )
    n = len(x) - 1

    def index(c, j):
        return x.index(round(c, 13)) + (n + 1 if j else 0)

    bounds = []
    for j in [0, 1]:
        for u in x:
            a = 1 - u if j else u
            if not a or a == 1:
                bounds.append((0.0, 0.0))
            else:
                bounds.append((q.M * log(a), q.m * log(a)))
    z0 = 2 * (n + 1)
    L = z0 + n
    A = Matrix(L + 1, bounds + [(q.m, q.M)] * n + [(0.0, 1e6)])
    for j, (a, b) in enumerate(zip(x, x[1:])):
        (a + b) / 2
        # Integral estimates from the Lipschitz condition and midpoint.
        for k in [0, 1]:
            u, v = (1 - b, 1 - a) if k else (a, b)
            if u == 0:
                continue
            p = (u + v) / 2
            w = log(v / u)
            err = p * log(p * p / (u * v)) / w
            for sg in [1, -1]:
                f = sg * (-1 if k else 1) / w
                A.row(
                    [(index(b, k), f), (index(a, k), -f), (z0 + j, -sg), (L, -err)],
                    0.0,
                    "moment",
                )
                A.row(
                    [(index(b, k), f), (index(a, k), -f)],
                    q.M if sg == 1 else -q.m,
                    "box",
                )
        if j:
            delta = (b - x[j - 1]) / 2
            for sg in [1, -1]:
                A.row([(z0 + j, sg), (z0 + j - 1, -sg), (L, -delta)], 0.0, "adjacent")
    for a, b, l, u in act:
        A.row([(index(a, 0), 1)], u, "EMF")
        A.row([(index(b, 0), -1)], -l, "EMF")
    cold = []
    for i, c, t, branches in liq:
        extra = q.width if i <= 513 else 0
        tc = t - q.eps - extra
        th = t + q.eps + extra
        hi = offset(c, th)
        lo = offset(c, tc)
        w = q.dh * abs(1 / th - 1 / T0) / R
        v = q.dh * abs(1 / tc - 1 / T0) / R
        rt = R * th
        I = [index(c, j) for j in [0, 1]]
        # Hot end: d_j <= 0 and both terminal solid constraints.
        for j in [0, 1]:
            ycap = {"current": [0.02, 0.07], "Kang": [0.4, 0.4], "pure": [0, 0]}[
                q.solid
            ][j]
            for y in (
                [0]
                if ycap == 0
                else np.unique(np.r_[0.0, ycap * np.linspace(0.03, 1, 15) ** 2])
            ):
                ex = 0.0
                if y > 0:
                    ex = R * th * (y * log(y) + (1 - y) * log(1 - y))
                    if q.solid == "current":
                        ex += [31027, 18325][j] * y
                    else:
                        ex += (
                            31078.51 * y
                            if not j
                            else y * (1 - y) * (11602.78 + 90734.39 * y)
                        )
                A.row(
                    [(I[j], 1 - y), (I[1 - j], y)],
                    ex / rt - (1 - y) * hi[j] - y * hi[1 - j] + w,
                    "hot" + str(i),
                )
        for j in branches:
            # Need d_host >= min_y (g_s(y)-y*d_other)/(1-y).
            # RHS concave, so secant below supplies a necessary inequality.
            k = 1 - j
            l, u = limits(c, tc, q)
            low = l[k] - lo[k] + v
            high = min(u[k] - lo[k] - v, -hi[k] + w)
            cold.append((i, I, j, low, high, lo, v, tc))
    for i, I, j, low, high, lo, v, tc in cold:
        assert high >= low

        def rhs(z):
            return (
                host((z + lo[1 - j] + v) * R * tc, tc, q.solid, j) / (R * tc)
                - lo[j]
                - v
            )

        p = rhs(low)
        slope = (rhs(high) - p) / (high - low)
        A.row([(I[1 - j], slope), (I[j], -1)], slope * low - p, "cold" + str(i))
    return A, cold


def test(q, refine=0, debug=False):
    A, cold = model(q)
    r = A.solve()
    if r.status == 2:
        return np.inf
    assert r.success, r.message
    if debug:
        pairs = sorted(
            [
                (abs(v), k)
                for k, v in zip(A.names, r.ineqlin.marginals)
                if k.startswith(("cold", "hot", "EMF"))
            ],
            reverse=True,
        )
        print(pairs[:10])
    for _ in range(refine):
        tab = {}
        for i, I, j, low, high, lo, v, tc in cold:
            k = I[1 - j]
            if k not in tab:
                l = A.solve([(k, 1)])
                u = A.solve([(k, -1)])
                if l.status == 2 or u.status == 2:
                    return np.inf
                assert l.success and u.success
                tab[k] = (l.fun - 1e-6, -u.fun + 1e-6)
            low, high = tab[k]

            def rhs(z):
                return (
                    host((z + lo[1 - j] + v) * R * tc, tc, q.solid, j) / (R * tc)
                    - lo[j]
                    - v
                )

            p = rhs(low)
            slope = (rhs(high) - p) / (high - low)
            A.row([(k, slope), (I[j], -1)], slope * low - p, "cold" + str(i))
        r = A.solve()
        if r.status == 2:
            return np.inf
        assert r.success
    return r.fun


if __name__ == "__main__":
    for k in ["1970", "2022", "both", "none"]:
        for px in [-1, 0, 4, 8]:
            q = Test(panel=k, activity=px)
            print(k, px, test(q, debug=px in [-1, 4]))

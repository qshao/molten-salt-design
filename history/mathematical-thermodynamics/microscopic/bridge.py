"""Constrained bipartite graph. A cation joins all the F distortions around it.

E in J/mol, bias and elastic coefficient in K. x = LiF fraction.
The graph sum is annealed over matchings at fixed vertex populations.
"""

from functools import lru_cache
import numpy as np
from scipy.optimize import root
from coupled import Fluid, oscillator, fit
from base import R


@lru_cache(None)
def stars(d):
    # Occupancies in the three possible spin states for a single cation star.
    from math import factorial

    occ = np.array([[a, d - a - b, b] for a in range(d + 1) for b in range(d + 1 - a)])
    logg = np.log([factorial(d) / np.prod([factorial(v) for v in row]) for row in occ])
    return occ, logg


def solve_system(fun, start, strict=False):
    ans = root(fun, start, tol=1.0e-10)
    if np.max(abs(ans.fun)) < 2.0e-9:
        return ans.x
    if strict:
        raise ArithmeticError((start, ans.x, ans.fun))
    return None


class Star(Fluid):
    def __init__(
        self,
        plan="compact",
        case="V51",
        n=1,
        elastic=1.0,
        scheme="shared",
        mode="local",
        ratio=1.0,
        bias="flat",
        degrees=None,
    ):
        super().__init__(8, plan, case, n, elastic, mode)
        self.scheme, self.ratio, self.bias = scheme, ratio, bias
        sh = self.shell
        self.zs = np.array([sh.z1, sh.z0])
        self.nk = sh.d[self.block] - self.nli
        self.count = np.array([self.nli, self.nk])
        self.local = np.vstack(
            [self.nli, *[row * self.ind[i] for row in self.count for i in [0, 2]]]
        )
        if degrees is None:
            degrees = (
                [{3: 1.0}, {4: 0.9, 5: 0.1}]
                if not plan.endswith("Na")
                else [{3: 1.0}, {3: 0.2, 4: 0.8}]
            )
        assert np.allclose([sum(k * v for k, v in b.items()) for b in degrees], self.zs)
        self.degrees = degrees
        self.groups = []
        for i, dist in enumerate(degrees):
            for d, f in dist.items():
                occ, logg = stars(d)
                mag = occ[:, 2] - occ[:, 0]
                act = occ[:, 2] + occ[:, 0]
                if scheme == "shared":
                    cost = (elastic * (d - 1) * act + act - mag**2) / (2 * d)
                elif scheme == "soft":
                    cost = (act - mag**2 / np.maximum(act, 1)) / 2.0
                elif scheme == "center":
                    cost = (elastic * act - mag**2 / d) / 2.0
                else:
                    raise ValueError(scheme)
                self.groups.append((i, d, f, occ, logg, cost * (1 if i == 0 else ratio)))

    def prepare(self, x, T, par):
        e, h, J = par
        sh = self.shell
        w = sh.w0 + x * sh.dw
        l = sh.z1 * x
        d = w @ sh.d
        q = l / d
        energy = (
            -self.y * e
            - R * h * self.s * ({"flat": 1.0, "field": self.y**0.5, "square": self.y}[self.bias])
        )
        g0, h0, cp0 = oscillator(T, self.case, self.n)
        if self.mode == "local":
            g = energy + g0 * self.act
            enthalpy = energy + h0 * self.act
            add = np.zeros(3)
        elif self.mode == "pair":
            g = enthalpy = energy
            add = 4 * x * (1 - x) * np.array([g0, h0, cp0])
        else:
            raise ValueError(self.mode)
        ref = l * np.log(q) + (d - l) * np.log1p(-q)
        return w, l, q, self.lg - g / (R * T), enthalpy, add, J / T, ref, np.array([x, 1 - x])

    def calc(self, y, aux, allstate=False):
        w, l, q, a, enthalpy, add, k, ref, xx = aux
        v = a + y @ self.local
        mx = np.maximum.reduceat(v.real, self.idx)
        exp = np.exp(v - mx[self.block])
        norm = self.reduce(exp)
        p = exp / norm[self.block]
        prob = p * w[self.block]
        r = (self.count * prob) @ self.ind.T
        r = r / r.sum(axis=1)[:, None]
        u = np.column_stack([y[1::2], y[1::2] * 0, y[2::2]])
        logb = np.log(r) - u
        qc = np.zeros_like(r)
        terms = np.zeros((2, 2), dtype=r.dtype)
        for i, d, f, occ, logg, cost in self.groups:
            lg = logg - k * cost + occ @ logb[i]
            ma = lg.real.max()
            weights = np.exp(lg - ma)
            z = weights.sum()
            dist = weights / z
            qc[i] += f * (dist @ occ) / self.zs[i]
            if allstate:
                terms[i, 0] += f * (ma + np.log(z))
                terms[i, 1] += f * (dist @ cost)
        delta = np.log(qc) - np.log(r)
        res = np.r_[prob @ self.nli - l, (delta[:, [0, 2]] - delta[:, 1, None]).ravel()]
        if allstate:
            return res, prob, mx + np.log(norm), terms, r, qc
        return res

    def full_state(self, x, T, par, y):
        aux = self.prepare(x, T, par)
        w, l, q, a, enthalpy, add, k, ref, xx = aux
        sh = self.shell
        res, prob, logz, terms, r, qc = self.calc(y, aux, True)
        g = R * T * (y[0] * l - w @ logz - xx @ terms[:, 0] - ref) + add[0]
        H = prob @ enthalpy + R * par[2] * (xx @ terms[:, 1]) + add[1]
        gx = (
            R
            * T
            * (
                sh.z1 * (y[0] - np.log(q))
                + sh.z0 * np.log1p(-q)
                - sh.dw @ logz
                - terms[0, 0]
                + terms[1, 0]
            )
        )
        if self.mode == "pair":
            gx += add[0] * (1 - 2 * x) / (x * (1 - x))
        return (
            np.array(
                [
                    g,
                    H,
                    gx,
                    prob @ self.s,
                    prob @ self.act,
                    xx @ terms[:, 1],
                    r[0] @ self.s3,
                    r[1] @ self.s3,
                ]
            ),
            res,
            r - qc,
        )

    s3 = np.array([-1, 0, 1])

    def start(self, x, T, par, amplitude=0.6):
        k = par[2] / T
        a = np.log(self.zs[0] * x / (self.zs[1] * (1.0 - x)))
        return np.array(
            [
                a,
                *[
                    v
                    for factor in [1, self.ratio]
                    for v in [
                        factor * k * (-amplitude - 0.28 * self.elastic),
                        factor * k * (amplitude - 0.28 * self.elastic),
                    ]
                ],
            ]
        )

    def evaluate(self, x, T, par, start=None, full=True, strict=True):
        if start is None:
            start = self.start(x, T, par)
        aux = self.prepare(x, T, par)
        y = solve_system(lambda y: self.calc(y, aux), start, False)
        if y is None:
            if strict:
                raise ArithmeticError((x, T, par, start))
            return None
        v, res, dr = self.full_state(x, T, par, y)
        if strict:
            assert np.max(abs(dr)) < 1e-8
        if not full:
            return v[0], v[1], v[3], v[4], y
        eps = 1.0e-20
        mat = np.array([self.calc(y + 1j * eps * col, aux).imag / eps for col in np.eye(len(y))]).T
        deriv = []
        for dx, dt in [(0.0, 1.0), (1.0, 0.0)]:
            a, b = x + eps * 1j * dx, T + eps * 1j * dt
            rhs = self.calc(y, self.prepare(a, b, par)).imag / eps
            dy = np.linalg.solve(mat, -rhs)
            deriv.append(self.full_state(a, b, par, y + 1j * eps * dy)[0].imag / eps)
        ht, hx = deriv
        if strict:
            assert abs(v[0] - T * ht[0] - v[1]) < 1e-4 and abs(hx[0] - v[2]) < 1e-4
        return np.r_[v[:2], ht[1], v[2], hx[2], v[3:], np.linalg.det(mat), y]


def initial(n, elastic=1.0):
    return [
        [3.0 + elastic * 4, 0.2, 0.5],
        [3.0 + elastic * 4, 0.1, 0.65],
        [3.0 + elastic * 3, 0.4, 0.3],
    ]


if __name__ == "__main__":
    from binary import Binary, score

    for scheme, elastic in [("shared", 0), ("shared", 1), ("soft", 1)]:
        for n in range(3):
            m = Star(n=n, elastic=elastic, scheme=scheme)
            for par in fit(m, starts=initial(n, elastic)):
                print(
                    scheme,
                    elastic,
                    n,
                    par.round(2),
                    np.round(np.array(score(Binary(m, par)))[[0, 1, 3, 4, 5, 6, 7, 10, 13]], 2),
                    flush=True,
                )

"""Annealed constrained shell model with two distortion states on mixed shells.

Local labels j=(geometry, contact pattern, spin). Nonmixed shells have spin 0.
z-regular random pairing of fluoride positions is annealed along with contacts.
This is a statistical model of a liquid, not a spatial lattice reconstruction.
"""

from functools import lru_cache
import numpy as np
from scipy.optimize import root, least_squares
from base import R, TB, H0, GB, HOT, vib
from shells import Shell


@lru_cache(None)
def oscillator(t, case, n):
    return vib(t, case, n)


class Fluid:
    def __init__(self, z=8, plan="compact", case="V51", n=1, elastic=0.0, mode="local"):
        self.z, self.plan, self.case, self.n, self.elastic, self.mode = (
            z,
            plan,
            case,
            n,
            elastic,
            mode,
        )
        self.shell = sh = Shell(plan)
        self.spins = np.array([-1.0, 0.0, 1.0])
        active = sh.val[5].astype(bool)
        labels = np.where(active[:, None], [[1, 0, 1]], [[0, 1, 0]])
        j, self.i = np.nonzero(labels)
        self.nli = sh.n[j]
        self.y = sh.y[j]
        self.s = self.spins[self.i]
        self.act = self.s**2
        self.block = sh.block[j]
        self.lg = sh.lg[j] - self.act * np.log(2)
        self.idx = np.r_[0, np.where(np.diff(self.block) != 0)[0] + 1]
        self.prod = self.spins[:, None] * self.spins
        self.ind = (self.i[None, :] == np.arange(3)[:, None]).astype(float)
        self.local = np.vstack([self.nli, self.ind[0] * z, self.ind[2] * z])
        self.extend = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
        self.pick = np.array([0, 2])
        self.reduce = lambda v: np.add.reduceat(v, self.idx, axis=-1)

    def prepare(self, x, T, par):
        """par = induction strength E (J/mol), local bias h (K), coupling J (K)."""
        e, h, J = par
        sh = self.shell
        w = sh.w0 + x * sh.dw
        l = sh.z1 * x
        d = w @ sh.d
        q = l / d
        energy = -self.y * e - R * h * self.s + 0.5 * self.elastic * R * J * self.act
        g0, h0, cp0 = oscillator(T, self.case, self.n)
        if self.mode == "local":
            g = energy + g0 * self.act
            enthalpy = energy + h0 * self.act
            cp = cp0 * self.act
            add = np.zeros(3)
        else:
            assert self.mode == "pair"
            g = enthalpy = energy
            cp = self.s * 0.0
            add = 4 * x * (1 - x) * np.array([g0, h0, cp0])
        k = J / (self.z * T)
        B = np.exp(k * self.prod)
        ref = l * np.log(q) + (d - l) * np.log1p(-q)
        return w, l, q, self.lg - g / (R * T), enthalpy, cp, add, k, B, ref

    def calc(self, y, aux, grad=False):
        w, l, q, a, enthalpy, cp, add, k, B, ref = aux
        v = a + y @ self.local
        mx = np.maximum.reduceat(v, self.idx)
        exp = np.exp(v - mx[self.block])
        norm = self.reduce(exp)
        logz = mx + np.log(norm)
        p = exp / norm[self.block]
        prob = p * w[self.block]
        m = self.ind @ prob
        u = self.extend @ y
        cav = m * np.exp(-u)
        v = B @ cav
        msg = np.log(v / v[1])
        residual = np.r_[prob @ self.nli - l, (u - msg)[self.pick]]
        if not grad:
            return residual
        return residual, p, prob, m, cav, logz, v, u

    def jac(self, y, aux):
        res, p, prob, m, cav, logz, v, u = self.calc(y, aux, True)
        w, l, q, a, enthalpy, cp, add, k, B, ref = aux

        def diff(features, du, dk):
            dprob = prob * (features - self.reduce(p * features)[..., self.block])
            dm = dprob @ self.ind.T
            dcav = dm * np.exp(-u) - cav * du
            dv = dcav @ B.T + dk[..., None] * ((self.prod * B) @ cav)
            dlog = dv / v
            dr = np.column_stack([dprob @ self.nli, (du - dlog + dlog[:, 1, None])[:, self.pick]])
            return dr, dprob, dcav

        return diff

    def evaluate(self, x, T, par, start=None, full=True, strict=True):
        aux = self.prepare(x, T, par)
        w, l, q, a, enthalpy, cp, add, k, B, ref = aux
        if start is None:
            start = np.array([np.log(q / (1 - q)), -0.5 * k, 0.6 * k])
        ans = root(self.calc, start, args=(aux,), tol=1.0e-10)
        y = ans.x
        res, p, prob, m, cav, logz, v, u = self.calc(y, aux, True)
        if max(abs(res)) > 1.0e-8 or not np.isfinite(res).all():
            if strict:
                raise ArithmeticError((x, T, par, start, res))
            return None
        total = cav.sum()
        pair = cav[:, None] * cav * B
        pair /= pair.sum()
        corr = np.sum(pair * self.prod)
        g = R * T * (y[0] * l - w @ logz - 0.5 * self.z * np.log(total) - ref) + add[0]
        H = prob @ enthalpy - R * par[2] * corr / 2 + add[1]
        if not full:
            return g, H, m[2] - m[0], m[2] + m[0], y
        # Implicit response to increasing log(T) plus a composition derivative.
        diff = self.jac(y, aux)
        mat = np.vstack([self.local, enthalpy / (R * T)])
        du = np.vstack([self.extend.T, np.zeros(3)])
        dk = np.array([0.0, 0.0, 0.0, -k])
        dr, dprob, dcav = diff(mat, du, dk)
        jac = dr[:3].T
        dy = np.linalg.solve(jac, -dr[3])
        wt = np.r_[dy, 1.0]
        dp = wt @ dprob
        dc = wt @ dcav
        dm = dc / cav
        field = dm[:, None] + dm - k * self.prod
        dcorr = np.sum(pair * (self.prod - corr) * field)
        C = (dp @ enthalpy - R * par[2] * dcorr / 2) / T + prob @ cp + add[2]
        sh = self.shell
        dp0 = sh.dw[self.block] * p
        dc0 = (self.ind @ dp0) * np.exp(-u)
        dlog0 = B @ dc0 / v
        dr0 = np.r_[dp0 @ self.nli - sh.z1, (-dlog0 + dlog0[1])[self.pick]]
        dx = np.linalg.solve(jac, -dr0)
        gx = R * T * (sh.z1 * (y[0] - np.log(q)) + sh.z0 * np.log1p(-q) - sh.dw @ logz)
        gxx = (
            R
            * T
            * (
                sh.z1 * dx[0]
                - sh.dw @ self.reduce(p * (dx @ self.local))
                - sh.z1 * sh.z0 / (w @ sh.d * x * (1 - x))
            )
        )
        if self.mode == "pair":
            gx += add[0] * (1 - 2 * x) / (x * (1 - x))
            gxx -= 2 * add[0] / (x * (1 - x))
        if strict:
            assert np.max(abs(pair.sum(axis=1) - m)) < 5e-8
            assert abs(prob @ self.nli - l) < 1e-8
        return np.r_[g, H, C, gx, gxx, m[2] - m[0], m[2] + m[0], corr, np.linalg.det(jac), y]


def fit(model, dh=0.0, hot=HOT, starts=None):
    if starts is None:
        starts = [
            [3, 0.15, 1.3],
            [6, 0.05, 1.5],
            [2, 0.6, 0.8],
            [4, 0.02, 1.1],
            [2, 0.3, 1.7],
            [5, 0.15, 2.0],
        ]

    def residual(arg):
        e, h, J = arg
        par = np.array([e, h, J]) * 1000
        raw = []
        for t in [TB, 1176.0, 1360.0]:
            r = model.evaluate(0.5, t, par, full=False, strict=False)
            if r is None or r[2] < -1.0e-7:
                raw.append(None)
            else:
                raw.append(r)
        if None in raw:
            return np.full(3, 1e2 + np.linalg.norm(arg))
        v, a, b = raw
        return np.array([(v[0] - GB) / 1000, (a[1] - H0 - dh) / 1000, (b[1] - a[1]) / 184 - hot])

    out = []
    for s in starts:
        r = least_squares(
            residual,
            s,
            bounds=([0.0, 1e-6, 0.0], [40.0, 6.0, 6.0]),
            xtol=2e-11,
            ftol=2e-11,
            gtol=2e-11,
            max_nfev=100,
        )
        if max(abs(r.fun)) < 1.0e-7 and all(np.linalg.norm(r.x - v) > 1.0e-5 for v in out):
            out.append(r.x)
    return [v * 1.0e3 for v in out]


if __name__ == "__main__":
    for n in (0, 1, 2):
        for elastic in [0.0, 1.0]:
            m = Fluid(n=n, elastic=elastic)
            for par in fit(m):
                print(n, elastic, par)
                print(
                    np.array(
                        [m.evaluate(0.5, t, par)[:9] for t in [TB, 950.0, 1176.0, 1360.0]]
                    ).round(3)
                )

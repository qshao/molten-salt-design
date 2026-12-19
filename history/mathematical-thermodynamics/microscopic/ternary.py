"""One liquid free energy and solid equilibrium for LiF-NaF-KF."""

import numpy as np
from scipy.optimize import root, brentq
from base import TE, E, R, p, save
from contact import amplitude, na_amplitude, calibrate, NAMES
from transfer import nak, Z as Z, I, J, response


def heat(x, t, h):
    """Molar fusion enthalpy at coexistence of liquid x with three solid solutions."""
    u = np.exp(-18895 / (R * t))
    v = (1 - u) * np.exp(-24770 / (R * t))
    k = x[2] / (1 - v)
    n = (x[1] - k * v) / (1 - u)
    assert min(k, n, 1 - k - n) > 0
    hf = (
        np.array([14518.0, 10847.0, 13763.0])
        - t * t * np.array([0.008709, 0.004950, 0.007211])
        + t * np.array([21.494, 23.978, 20.962])
        - 2 * np.array([265000.0, 107000.0, 0.0]) / t
    )
    return x @ hf + h - k * v * 24770 - n * u * 18895


def interaction(z, law):
    # Rows are the Li-Na, Li-K and Na-K pair weights. Columns count each species.
    if law == "shared":
        return 2 * z[None, :] / (z[I] + z[J])[:, None]
    if law == "muggianu":
        return 1 + ((z[I] - z[J]) / (z[I] + z[J]))[:, None] * (np.eye(3)[I] - np.eye(3)[J])
    raise ValueError(law)


class Mixture:
    def __init__(self, ampl, exponent=0.5, law="shared", na="flat", third="reference"):
        self.ampl, self.na, self.third = ampl, na, third
        self.z = Z**exponent
        self.coef = interaction(self.z, law)
        self.law = law
        if third == "predicted":
            self.w = response(z=self.z)[1]
        else:
            assert third == "reference"
        u = np.exp(-18895 / (R * TE))
        v = (1 - u) * np.exp(-24770 / (R * TE))
        residual = np.array([0.0, np.log1p(-u), np.log1p(-v)]) - self.mu(E, TE, False)
        self.B = np.linalg.solve(p.f.terms(E)[:, 2:5], residual)

    def amplitudes(self, t):
        f = na_amplitude(t, self.na)
        g = self.ampl(t)
        b = nak(t) if self.third == "reference" else self.w @ np.array([f, g])
        return np.array([f, g, b])

    def values(self, x, t, anchor=False):
        x = np.asarray(x)
        w = 4 * x[I] * x[J] / (self.coef @ x)
        ans = w @ self.amplitudes(t)
        if anchor:
            ans[0] += R * t * x @ p.f.terms(x)[:, 2:5] @ self.B
        return ans

    def partials(self, x):
        x = np.asarray(x)
        d = self.coef @ x
        v = 4 * x[I] * x[J] / d
        return (
            (4 * (x[I, None] * np.eye(3)[J] + x[J, None] * np.eye(3)[I]) - v[:, None] * self.coef)
            / d[:, None]
        ).T

    def mu(self, x, t, anchor=False):
        out = np.log(x) + (p.f.fusion(t) + self.partials(x) @ self.amplitudes(t)[:, 0]) / (R * t)
        return out + p.f.terms(x)[:, 2:5] @ self.B if anchor else out

    def drive(self, x, t, anchor=False):
        return p.f.solid(self.mu(x, t, anchor), t)

    def liquidus(self, x, anchor=False):
        jac = self.partials(x)
        b = p.f.terms(x)[:, 2:5] @ self.B if anchor else np.zeros(3)

        def fun(t):
            out = np.log(x) + (p.f.fusion(t) + jac @ self.amplitudes(t)[:, 0]) / (R * t)
            return max(p.f.solid(out + b, t))

        return brentq(fun, 620, 1200)

    def eutectic(self, anchor=False):
        def fn(v):
            a, b, t = v
            return self.drive([a, b, 1 - a - b], t, anchor)

        r = root(fn, [*E[:2], TE])
        assert r.success and max(abs(r.fun)) < 1.0e-7
        a, b, t = r.x
        x = np.array([a, b, 1 - a - b])
        return x, t, heat(x, t, self.values(x, t, anchor)[1])

    def fusion(self):
        return heat(E, TE, self.values(E, TE)[1])

    def stats(self):
        x, t, h = self.eutectic()
        assert max(abs(self.drive(E, TE, True))) < 1e-10
        sc = [*x, t, h, self.fusion(), *self.B]
        for anchor in (False, True):
            sc.extend([self.liquidus(p.ANL, anchor), *p.scores(self, anchor)[1]])
        ts = 273.15 + np.arange(500, 701, 50)
        vals = np.array([(E @ p.CP_PURE + self.values(E, t)[2]) / (E @ p.MASS) for t in ts])
        return [*sc, *p.metrics(vals - np.array([1.63, 1.64, 1.65, 1.64, 1.66])), *vals]


FIELDS = "xLi xNa xK free_T free_H anchored_H B0 B1 B2 ANL_free db_free_rms db_free_max ANL_fixed db_fixed_rms db_fixed_max cp_anl_rms cp_anl_max cp773 cp823 cp873 cp923 cp973"


def run():
    rows = []
    eta = 2 * np.arctanh(calibrate()) / np.log(4.1 / 3)
    for name in NAMES:
        func = amplitude(name)
        for law in ["shared", "muggianu"]:
            for label, exp in [("equal", 0.0), ("rms", 0.5), ("contact", 1.0), ("fit", eta)]:
                if label == "equal" and law == "muggianu":
                    continue
                for na in ["flat", "inverse"]:
                    for third in ["reference", "predicted"]:
                        m = Mixture(func, exp, law, na, third)
                        rows.append([name, law, label, exp, na, third, *m.stats()])
    save("ternary", "mode law label exponent na third " + FIELDS, rows)


if __name__ == "__main__":
    run()

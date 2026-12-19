"""Stress the local entropy assumption and separate selection from calibration."""

import numpy as np
from base import p, E, save, R
from motif import Motif, cal, MAIN, ETA, probability
from ternary import Mixture, Z
from transfer import nak


class Alternative(Motif):
    def __init__(self, f, eta, n, exponent, annealed, na="flat", law="shared", shift=0.0):
        self.shift = shift
        Mixture.__init__(self, f, eta, law, na)
        self.n = n
        self.lam = 0.0
        self.exponent = exponent
        self.annealed = annealed
        self.weights = (Z / 3.0) ** exponent

    def amplitudes(self, t):
        a = super().amplitudes(t)
        a[2, 0] += self.shift * t
        return a

    def term(self, x):
        x = np.array(x)
        total = self.weights @ x
        prob = probability(x * self.weights / total, self.n)
        grad = prob * (np.asarray(self.n) / x - sum(self.n) * self.weights / total)
        if self.annealed:
            c = np.expm1(-self.lam)
            g = -np.log1p(c * prob)
            slope = -c / (1 + c * prob)
        else:
            g = self.lam * prob
            slope = self.lam
        return g, g + slope * grad

    def mu(self, x, t, anchor=False):
        return Mixture.mu(self, x, t, False) + (self.term(x)[1] if anchor else 0.0)

    def values(self, x, t, anchor=False):
        out = Mixture.values(self, x, t, False)
        if anchor:
            out[0] += R * t * self.term(x)[0]
        return out


def check(o):
    x = np.array([0.34, 0.2, 0.46])

    def val(x):
        return x.sum() * o.term(x / x.sum())[0]

    mu = o.term(x)[1]
    assert abs(x @ mu - val(x)) < 1.0e-9
    for v, d in zip(mu, 1.0e-6 * np.eye(3)):
        assert abs(v - (val(x + d) - val(x - d)) / 2.0e-6) < 1.0e-7


def run():
    rows = []
    for name in ["mean", "rotor"]:
        f = cal(name)
        for scenario, eta, na, law, shift in [
            ("main", ETA, "flat", "shared", 0.0),
            ("equal", 0.0, "flat", "shared", 0.0),
            ("muggianu", ETA, "flat", "muggianu", 0.0),
            ("Na_inverse", ETA, "inverse", "shared", 0.0),
            ("Na_zero", ETA, "zero", "shared", 0.0),
            ("NaK_low", ETA, "flat", "shared", (-31.9238 - nak(972.15)[0]) / 972.15),
            ("NaK_high", ETA, "flat", "shared", (616.21738 - nak(994.15)[0]) / 994.15),
        ]:
            for exponent in (0.0, 0.5, 1.0):
                for annealed in [False, True]:
                    o = Alternative(f, eta, MAIN, exponent, annealed, na, law, shift)
                    val = o.tune()
                    if val is None:
                        rows.append([name, scenario, exponent, annealed, *[np.nan] * 10])
                        continue
                    check(o)
                    delta = max(abs(np.array(val[1:4]) - E))
                    rows.append(
                        [name, scenario, exponent, annealed, *val[:8], delta, o.liquidus(E)]
                    )
                    if name == "mean" and (scenario == "main" or exponent == 0 and not annealed):
                        print(scenario, exponent, annealed, np.round(rows[-1][4:], 4))
    save(
        "alternatives",
        "model scenario exponent annealed lambda_ Li Na K fusion ANL db_rms db_max composition_max nominal_T",
        rows,
    )

    # Can the descriptor be chosen only from the gradients required at E?
    # score all 20 by distance to direction, with one least-squares coefficient.
    from motif import powers, grad

    scores = []
    for name in ["mean", "rotor", "tree8", "inverse"]:
        o = Mixture(cal(name), ETA)
        r = p.f.terms(E)[:, 2:5] @ o.B
        for d in range(3, 7):
            for n in powers(d):
                u = grad(E, n)
                coeff = r @ u / (u @ u)
                residual = np.linalg.norm(r - coeff * u) / np.linalg.norm(r)
                scores.append([name, *n, coeff, residual])
        print(name, sorted([r for r in scores if r[0] == name], key=lambda y: y[-1])[:2])
    save("direction", "model Li Na K coefficient relative_residual", scores)


if __name__ == "__main__":
    run()

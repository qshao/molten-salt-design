"""Tests of the reductions, analytic derivatives, capacity bound and limiting cases."""

from itertools import product
import unittest
import numpy as np
from numpy.testing import assert_allclose as close
from scipy.special import softmax, logsumexp
from scipy.optimize import brentq, minimize_scalar

from capacity import ceiling, drops, HI, LO, VIB
from patches import patch, electronic
from sharing import (
    binary,
    ternary,
    CASES,
    CENTRAL,
    FLINAK,
    PAIRS,
    LI_K,
    thermal,
    R,
    pure_fusion,
    fusion,
    observations,
    liquidus,
    solid_drives,
)
from spectral import TANGENT, T0


class Reductions(unittest.TestCase):
    def test_projected_electronic_response(self):
        # Synthetic two dipoles and three charge changes in scaled coordinates.
        rng = np.random.default_rng(75)
        B = np.array([[0.0, 0.0, 1.0, 1.0, 1.0]]).T
        for _ in range(12):
            a = rng.normal(size=(5, 5))
            a = a.T @ a + np.eye(5)
            f = rng.normal(size=5)
            z, energy = electronic(a, f, B)
            kkt = np.block([[a, B], [B.T, np.zeros((1, 1))]])
            direct = np.linalg.solve(kkt, np.r_[f, 0])[:-1]
            close(z, direct, atol=1e-12)
            close(B.T @ z, 0, atol=1e-12)
            close(energy, z @ a @ z / 2 - f @ z)
            self.assertLessEqual(energy, 0)
            close(electronic(a, f + 2 * B[:, 0], B)[0], z, atol=1e-12)

    def test_exact_count_and_gaussian_elimination(self):
        from scipy.integrate import quad

        p = type(LI_K)(LI_K.u, modes=LI_K.modes)
        for n in (2, 4, 8):
            m = np.array([sum(z) for z in product((-1, 1), repeat=n)])
            for t in (800.0, 1020.0, 1360.0):
                _, h, j = CENTRAL
                en = -h * m - j * m * m / (2 * n)
                prob = softmax(-en / t)
                g, h0, c = p.values(t)
                calc = [
                    g - R * t * (logsumexp(-en / t) - n * np.log(2)) / n,
                    h0 + R * (prob @ en) / n,
                    c + R * (prob @ (en - prob @ en) ** 2) / (n * t * t),
                ]
                close(patch(n, t), calc, atol=1e-9)
                # Direct integration over a Gaussian local coordinate.
                fn = lambda q: (
                    np.exp(-q * q / 2)
                    * np.cosh(h / t + np.sqrt(j / (n * t)) * q) ** n
                    / np.sqrt(2 * np.pi)
                )
                area = quad(fn, -16, 16, epsabs=1e-11)[0]
                close(g - R * t * np.log(area) / n, calc[0], atol=1e-8)

    def test_sharp_secant(self):
        rng = np.random.default_rng(1)
        for d in (2, 3, 4, 16, 64, 128, 256):
            peak, limit, e = ceiling(d)

            def slope(E):
                w = softmax(-E / HI, axis=-1) - softmax(-E / LO, axis=-1)
                return np.sum(w * E, axis=-1) / (HI - LO)

            close(slope(np.r_[0.0, [e] * (d - 1)]), limit)
            self.assertLess(limit, peak)
            samples = rng.uniform(0, 15000, (500, d))
            self.assertLessEqual(max(slope(samples)), limit + 1e-10)
            fit = minimize_scalar(
                lambda y: -slope(np.r_[0.0, [y] * (d - 1)]), bounds=(0, 20000), method="bounded"
            )
            close(-fit.fun, limit)
        close(drops()[0], 9.000172760531694)

    def test_binary_identities(self):
        for case, x, t in product(CASES, (0.11, 0.35, 0.5, 0.8), (780.0, 1020.0, 1250.0)):
            g, h, c, gx, xx, d = binary(x, t, case)
            self.assertGreater(d, 0.0)
            self.assertGreater(xx + R * t / (x * (1 - x)), 0.0)
            dt = 0.002
            p = binary(x, t + dt, case)
            m = binary(x, t - dt, case)
            close(h, g - t * (p[0] - m[0]) / (2 * dt), atol=1e-5)
            close(c, (p[1] - m[1]) / (2 * dt), atol=1e-6)
            dx = 1e-6
            p = binary(x + dx, t, case)
            m = binary(x - dx, t, case)
            close(gx, (p[0] - m[0]) / (2 * dx), atol=1e-5)
            close(xx, (p[3] - m[3]) / (2 * dx), atol=2e-5)
            close(fusion(t), np.array(pure_fusion(t))[[0, 2]])
            close(binary(0.5, t, case)[:3], LI_K.values(t))
            close(binary(0.0, t, case)[:3], 0.0)
            close(binary(1.0, t, case)[:3], 0.0)
            close(
                thermal(t, 0.3, case, (100.0, 23.0, 0.0))[:3],
                thermal(t, 0.3, "contact", (100.0, 23.0, 0.0))[:3],
            )

    def test_ternary_partials(self):
        for case, system in product(CASES, (FLINAK, PAIRS)):
            for x in (np.array([0.465, 0.115, 0.42]), np.array([0.25, 0.6, 0.15])):
                t = 930.0
                g, h, c, mu = ternary(x, t, case, system)
                close(x @ mu, g)

                def extensive(n):
                    return n.sum() * ternary(n / n.sum(), t, case, system)[0]

                for i, dn in enumerate(1e-6 * np.eye(3)):
                    close(mu[i], (extensive(x + dn) - extensive(x - dn)) / 2e-6, atol=1e-5)
                dt = 0.002
                p = ternary(x, t + dt, case, system)
                m = ternary(x, t - dt, case, system)
                close(h, g - t * (p[0] - m[0]) / (2 * dt))
                close(c, (p[1] - m[1]) / (2 * dt))
            for a in (0.2, 0.5, 0.9):
                close(ternary([a, 0.0, 1 - a], t, case, system)[:3], binary(a, t, case)[:3])
        close(
            solid_drives(
                [0.46520709030572416, 0.11390075796579648, 0.42089215172848], 732.9, "contact"
            ),
            0,
            atol=1e-8,
        )

    def test_reference_reproduction(self):
        x, _, z, _ = observations()["liquidus"]
        residual = liquidus(x, "contact") - z
        close(np.sqrt(np.mean(residual**2)), 3.9667568506366)
        close(max(abs(residual)), 8.8077124928247)
        close(TANGENT.values(T0)[:2], LI_K.values(T0)[:2])
        close(TANGENT.values(T0)[2] + VIB.values(T0)[2], LI_K.values(T0)[2])
        close(
            brentq(lambda t: max(solid_drives([0.465, 0.115, 0.42], t, "contact")), 732.9, 1360),
            734.5955482267,
        )


if __name__ == "__main__":
    unittest.main()

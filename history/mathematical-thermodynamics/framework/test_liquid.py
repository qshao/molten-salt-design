"""Algebraic checks, synthetic examples and regression against the original calculator."""

import sys
import unittest
from dataclasses import replace
from itertools import combinations, permutations
from math import isclose
from pathlib import Path

from audit import bounds, reconstruct
from liquid import Liquid, Pair, R
from references import FLINAK as f, LI_K, LI_NA, NA_K

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "microscopic"))
import flinak


class Tests(unittest.TestCase):
    def near(self, a, b):
        self.assertTrue(isclose(a, b, rel_tol=2e-9, abs_tol=1e-6), (a, b))

    def test_regression(self):
        self.assertEqual(f.count, 10)
        for t in (732.9, 800, 950, 1000, 1176, 1360):
            for x in (
                (0.465, 0.115, 0.42),
                (0.2, 0.25, 0.55),
                (0.01, 0.9, 0.09),
                (0.93, 0.04, 0.03),
            ):
                g, h, c, mu = f.values(x, t)
                old = flinak.liquid(x, t)
                for v, k in zip((g, h, c), ("Gex_J_mol", "Hex_J_mol", "Cpex_J_mol_K")):
                    self.near(v, old[k])
                from math import log

                for u, z, v in zip(mu, old["ln_activity"], x):
                    self.near(u, R * t * (z - log(v)))

    def test_derivatives_and_gibbs_duhem(self):
        for t in (800, 1020, 1290):
            for x in ((0.465, 0.115, 0.42), (0.3, 0.5, 0.2)):
                g, h, c, mu = f.values(x, t)
                self.near(g, sum(v * u for v, u in zip(x, mu)))
                dt = 0.002
                gp, hp, *_ = f.values(x, t + dt)
                gm, hm, *_ = f.values(x, t - dt)
                self.near(h, g - t * (gp - gm) / (2 * dt))
                self.near(c, (hp - hm) / (2 * dt))
                for i in (0, 1):

                    def shift(delta):
                        y = list(x)
                        y[i] += delta
                        y[2] -= delta
                        return f.values(y, t)

                    dx = 1e-6
                    gp, _, _, mp = shift(dx)
                    gm, _, _, mm = shift(-dx)
                    self.near((gp - gm) / (2 * dx), mu[i] - mu[2])
                    self.near(sum(z * (a - b) for z, a, b in zip(x, mp, mm)) / (2 * dx), 0.0)

    def test_edges_and_vertices(self):
        for i in range(3):
            v = tuple(float(i == j) for j in range(3))
            g, h, cp, mu = f.values(v, 1000)
            self.assertEqual((g, h, cp, mu[i]), (0, 0, 0, 0))
        for (i, j), p in zip(combinations(range(3), 2), f.pairs):
            edge = Liquid(
                (f.labels[i], f.labels[j]),
                (f.descriptors[i], f.descriptors[j]),
                (p,),
                f.interval,
                f.exponent,
            )
            for a in (0, 0.2, 0.5, 0.91, 1):
                x = [0.0] * 3
                x[i] = a
                x[j] = 1 - a
                values = f.values(x, 1030)
                reduced = edge.values((a, 1 - a), 1030)
                for u, v in zip(
                    values[:3] + (values[3][i], values[3][j]), reduced[:3] + reduced[3]
                ):
                    self.near(u, v)
                if a == 0.5:
                    for u, v in zip(values, p.values(1030)):
                        self.near(u, v)

    def test_relabel(self):
        x = (0.3, 0.2, 0.5)
        g, h, c, m = f.values(x, 1200)
        pairs = dict(zip(combinations(range(3), 2), f.pairs))
        for order in permutations(range(3)):

            def perm(v):
                return tuple(v[i] for i in order)

            p = tuple(pairs[tuple(sorted(k))] for k in combinations(order, 2))
            other = Liquid(
                perm(f.labels),
                perm(f.descriptors),
                p,
                f.interval,
                f.exponent,
                (perm(f.motif[0]), f.motif[1]),
            )
            a, b, d, v = other.values(perm(x), 1200)
            for left, right in zip((a, b, d) + v, (g, h, c) + perm(m)):
                self.near(left, right)

    def test_same_thermal_law_different_parameters(self):
        # Synthetic binary with both background and ordering. No salt attribution.
        p = Pair(-1200.0, s=-0.4, c=0.7, h=130.0, j=450.0)
        q = Liquid(("A", "B"), (2.0, 3.0), (p,), (750.0, 1450.0), exponent=0.3)
        self.assertEqual(q.count, 6)
        for t in (800.0, 1000.0, 1300.0):
            g, h, c, _ = q.values((0.5, 0.5), t)
            gp, hp, *_ = q.values((0.5, 0.5), t + 0.002)
            gm, hm, *_ = q.values((0.5, 0.5), t - 0.002)
            self.near(h, g - t * (gp - gm) / 0.004)
            self.near(c, (hp - hm) / 0.004)

    def test_exclusions(self):
        with self.assertRaises(ValueError):
            replace(f, pairs=(LI_NA, replace(LI_K, s=1.0), NA_K))
        with self.assertRaises(ValueError):
            replace(f, pairs=(LI_NA, LI_K))
        with self.assertRaises(ValueError):
            Pair(2.0, j=1.0)
        with self.assertRaises(ValueError):
            f.values((-0.1, 0.1, 1), 800)
        with self.assertRaises(ValueError):
            f.values((0.2, 0.3, 0.5), 2000)

    def test_cross_temperature(self):
        for t in (800.0, 1000.0, 1176.0, 1360.0):
            g, h, c = LI_K.values(t)
            a, b, d = Pair(0.0, modes=LI_K.modes).values(t)
            result = reconstruct(t, (h - g - b + a) / t, c - d, h - b)
            self.assertIsNotNone(result)
            for actual, expected in zip(result, (LI_K.h, LI_K.j, LI_K.u)):
                self.near(actual, expected)
        self.assertIsNone(reconstruct(1000.0, NA_K.s, 0.0, NA_K.u))

    def test_entropy_bound(self):
        lo, _ = bounds(NA_K.s)
        self.near(lo, 1.1716875408106113)
        for j in (0.0, 100.0, 1100.0):
            p = Pair(-100.0, h=100.0, j=j)
            g, h, c = p.values(950)
            lo, hi = bounds((h - g) / 950)
            if j == 0:
                self.near(lo, c)
            else:
                self.assertTrue(lo < c < hi)


if __name__ == "__main__":
    unittest.main()

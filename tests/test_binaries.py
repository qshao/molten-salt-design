"""Checks on the five liquid functions and the eutectic response in Section S10."""

import unittest

from tools.binaries import R, SALTS, X, eutectic, fields, solve


class BinaryTests(unittest.TestCase):
    def test_original_composition_conventions(self):
        for x in (0.18, 0.5, 0.81):
            y = 1 - x
            for key, (u, v) in {
                "LK-Cl": (-17570 - 377 * x, -7.627 + 4.958 * x),
                "LK-F": (-19251 - 1205 * y + 4732 * y * y, -1.375 - 3.146 * x),
                "NC-Cl": (-4310 + 418 * x, -5.764 + 5.901 * x),
                "NC-F": (955 + 2718 * x, 0),
                "NR-F": (375, -2.658 + 4.140 * y - 4.702 * y * y),
            }.items():
                h, s = fields(key)
                self.assertAlmostEqual(h(x), x * y * u, places=10)
                self.assertAlmostEqual(s(x), x * y * v, places=12)

    def test_eutectic_response(self):
        # Re-solve both saturation conditions on either side of each state.
        for key in SALTS:
            h, s = fields(key)
            delta = (s - s(1 - X)) / 2
            eps = 1.0e-4
            for eta in (0.0, 0.5, 1.0):
                p = s - (1 - eta) * delta
                x, t, q = eutectic(key, h, p)
                ta = eutectic(key, h, p - eps * delta)[1]
                tb = eutectic(key, h, p + eps * delta)[1]
                self.assertAlmostEqual(
                    (tb - ta) / (2 * eps), -t * t * delta(x) / q, delta=1e-5
                )
                self.assertAlmostEqual(solve(key, x, h, p)[0], t, places=7)

    def test_fixed_composition_response(self):
        for key, salts in SALTS.items():
            h, s = fields(key)
            delta = (s - s(1 - X)) / 2
            sym = s - delta
            x = 0.5
            t, salt, heat = solve(key, x, h, sym)
            eps = 1.0e-4
            ta = solve(key, x, h, sym - eps * delta)[0]
            tb = solve(key, x, h, sym + eps * delta)[0]
            ds = (0.5 - salts.index(salt)) * s.deriv()(x)
            self.assertAlmostEqual(
                (tb - ta) / (2 * eps), -t * t * ds / heat, delta=1e-5
            )

    def test_equimolar_eutectic_limit(self):
        # Construct a test entropy with a linear correction
        # to its slope to force simultaneous saturation exactly at x = 1/2.
        from tools.binaries import fusion, Z
        from math import log

        h, _ = fields("LK-F")
        x, t = 0.5, 770.0
        a, b = (fusion(i, t) for i in SALTS["LK-F"])
        value = ((a + b) / 2 + h(x)) / t + R * log(x)
        slope = (a - b + h.deriv()(x)) / t
        p = 4 * Z * (value + slope * (X - x))
        delta = 4 * Z * (X - x)
        eps = 1.0e-4
        xa, ta, _ = eutectic("LK-F", h, p - eps * delta)
        xb, tb, _ = eutectic("LK-F", h, p + eps * delta)
        self.assertAlmostEqual((tb - ta) / (2 * eps), 0.0, delta=1.0e-5)
        self.assertAlmostEqual((xa + xb) / 2, 0.5, places=8)
        curvature = 4 * R + h.deriv(2)(x) / t - p.deriv(2)(x)
        self.assertAlmostEqual((xb - xa) / (2 * eps), 1 / curvature, places=8)

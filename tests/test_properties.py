"""Conditional joint thermal and calorimetric checks for the revised article."""

import unittest
import numpy as np
from saltbounds.properties import D, Family, drops, intersection, iv
from saltbounds.scenarios import Example, candidate
from saltbounds.crystals import solve


class JointEvents(unittest.TestCase):
    def test_invariant_exclusions(self):
        self.assertEqual(intersection(2), (D("624.15"), D("625.15")))
        for mode, x, t in [("fixed", 0.58209, 625.39), ("printed", 0.58218, 625.30)]:
            family = Family(mode, mesh=400)
            for s in (0, 1):
                self.assertGreater(family.bounds(family.dr(x, s, t))[0], 0)

    def test_pure_transfers_cancel(self):
        a, b, c = drops("shared")
        lam = (b[0] - a[0]) / (c[0] - a[0])
        for i in (3, 4):
            self.assertEqual(b[i] - (1 - lam) * a[i] - lam * c[i], 0)

    def test_joint_examples(self):
        f = Family("shared", mesh=200, onset=intersection(2), probe=".5824")
        obj = f.activity(0.582, 0, 900)
        # The probe is a sufficient construction and must never justify exclusion.
        with self.assertRaisesRegex(ValueError, "necessary constraints"):
            f.bounds(obj)
        a, b = [candidate(f, obj.times(sign)).check() for sign in (-1, 1)]
        for item in (a, b):
            self.assertLess(max(item["early_max"], item["final_max"]), 2)
        self.assertGreater(abs(a["H582"] - b["H582"]), 1000)
        self.assertGreater(b["aK"] - a["aK"], 0.024)

    def test_intersection_by_interpolation(self):
        for x, t, limit, target in [
            (0.582, 900, 12, 0.22775),
            (0.725, 1070.51, 24, 0.136),
        ]:
            for mode in ("fixed", "shared"):
                f = Family(mode, limit=24 if mode == "fixed" else limit, mesh=200)
                obj = f.activity(x, 0, t)
                a, b = [candidate(f, obj.times(s)) for s in (-1, 1)]
                v = np.log(target / a.activity(x, 0, t)) / np.log(
                    b.activity(x, 0, t) / a.activity(x, 0, t)
                )
                self.assertTrue(0 < v < 1)
                trial = Example(f, (1 - v) * a.v + v * b.v)
                trial.check()
                self.assertAlmostEqual(trial.activity(x, 0, t), target)

    def test_separation_at_high_temperature(self):
        bounds = []
        for mode in ("fixed", "shared"):
            f = Family(mode, mesh=200)
            bounds.append(f.bounds(f.activity(0.725, 0, 1070.51)))
        lower, upper = bounds[0][0], bounds[1][1]
        self.assertGreater(iv.exp(lower), 0.13338)
        self.assertLess(iv.exp(upper), 0.12559)
        self.assertGreater((lower - upper) * 8.314462618 * 1070.51, 535)

    def test_corrupt_curve(self):
        f = Family()
        for bad in (np.zeros(f.size + 1), np.full(f.size, np.nan)):
            with self.assertRaisesRegex(ValueError, "curve data"):
                Example(f, bad)

    def test_mixed_solid_balance(self):
        seed = {f"B{i}": int(i < 7) for i in range(1, 15)}
        a, b = [solve(24700, s, seed) for s in (-1, 1)]
        self.assertLess(max(a["worst"], b["worst"]), 2)
        self.assertEqual(a["solid"], 0)
        self.assertGreater(b["solid"], 0.02)
        self.assertAlmostEqual((1 - b["solid"]) * b["xl"] + b["solid"] * b["y"], 0.4)

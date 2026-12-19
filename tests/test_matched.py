import json
import unittest
from pathlib import Path

import numpy as np

from saltbounds import matched as m
from saltbounds.data import load_json

results = Path(__file__).resolve().parents[1] / "results"
case = load_json(results / "saturation_curves.json")[0]


class MatchedComparisons(unittest.TestCase):
    def test_transfer_widths_and_stability(self):
        for limit, expected in ((12, (10.8, 12.8)), (24, (2.1, 4.8))):
            widths = []
            for mode in ("free", "shared"):
                low, high = m.transfer_bounds(mode, limit)
                a, b = m.transfer_examples(mode, limit, 400)
                self.assertLess(low, a["mu"])
                self.assertLess(b["mu"], high)
                self.assertLess(a["TL"], 830)
                self.assertGreater(b["TL"], 830)
                widths.append((b["mu"] - a["mu"], high - low))
            (i, o), (j, p) = widths
            self.assertGreater(100 * (1 - p / i), expected[0])
            self.assertLess(100 * (1 - j / o), expected[1])

    def test_matched_profile(self):
        fam, a, b = m.featured(case)
        rows = m.same_curve(case)
        self.assertEqual(len(rows), 6)
        for r in rows:
            np.testing.assert_array_equal(r["values"][fam.m :], a[fam.m :])
        temps = [r["TL"] for r in rows]
        np.testing.assert_allclose(
            temps,
            [827.48626, 835.54926, 827.60824, 832.40256, 827.60824, 832.40256],
            atol=1e-5,
            rtol=0,
        )
        for bound in m.same_curve_bounds(case):
            selected = temps[2:] if bound["fixS"] else temps
            self.assertLess(bound["lo"], min(selected))
            self.assertGreater(bound["hi"], max(selected))

    def test_margins(self):
        (a, b), res = m.diagnostics(case)
        self.assertAlmostEqual(a["edge"], 0.399386833)
        self.assertAlmostEqual(0.6 * (b["K"] - a["K"]) + 0.4 * (b["Li"] - a["Li"]), 0)
        np.testing.assert_allclose([r["ratio"] for r in res], [1, -1, 1], atol=2e-6)
        self.assertEqual([a["near_limit"], b["near_limit"]], [5, 5])
        for r in m.interior(200):
            self.assertLess(r["ratio"], 0.922)
            self.assertGreaterEqual(r["sign"] * r["mu"], 55)

    def test_heat_paths(self):
        positive = next(
            r
            for r in json.loads((results / "thermal_curves.json").read_text())
            if r["c"] == 7 and r["name"] == "both"
        )
        rows = m.heat_comparison(case, positive)
        np.testing.assert_allclose(
            [[r[k] for k in ("first", "full", "total")] for r in rows],
            [
                [279.64, 288.08, 303.90],
                [279.64, 288.03, 304.03],
                [261.09, 269.08, 284.99],
            ],
            atol=0.005,
            rtol=0,
        )

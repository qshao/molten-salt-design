import unittest

from saltbounds.slope import shared_heat, local_bounds


class Saturation(unittest.TestCase):
    def test_local_constraints(self):
        (a, b), pair = shared_heat(mesh=100)
        m = len(pair["grid"])
        self.assertEqual(pair["pair"][0][m:], pair["pair"][1][m:])
        for key in ("H400", "S400", "Gex400", "Gamma", "K_partialH"):
            self.assertAlmostEqual(a[key], b[key])
        self.assertAlmostEqual(
            b["K_drive_Jmol"] - a["K_drive_Jmol"],
            -0.4 * (b["Gex_slope"] - a["Gex_slope"]),
        )
        self.assertLess(a["T"], 830)
        self.assertGreater(b["T"], 830)
        self.assertEqual(a["solid_pct"], 0)
        self.assertGreater(b["solid_pct"], 0.6)

    def test_full_data(self):
        feed, eut = local_bounds(14, 100)
        self.assertLess(feed["drive_hi"], -48)
        self.assertGreater(feed["drive_lo"], -170)
        self.assertGreater(eut["Gamma_lo"], 2.14)
        self.assertLess(eut["Gamma_hi"], 2.475)

    def test_reference_change(self):
        (a, b), _ = shared_heat(shift=True)
        self.assertAlmostEqual(a["T"], 827.545, places=3)
        self.assertAlmostEqual(b["T"], 832.467, places=3)
        self.assertAlmostEqual(a["K_partialH"], b["K_partialH"])

    def test_reduced_variation(self):
        (a, b), _ = shared_heat(minimum_drive=55)
        self.assertLessEqual(a["K_drive_Jmol"], -54.99)
        self.assertGreaterEqual(b["K_drive_Jmol"], 54.99)
        self.assertAlmostEqual(b["solid_pct"], 0.571, places=3)

    def test_small_common_offset(self):
        (a, b), rec = shared_heat(
            temperature_width="1.9", probe=".5825", common_shifts=None
        )
        self.assertGreater(a["T"], 828.15)
        self.assertLess(a["T"], 830)
        self.assertGreater(b["T"], 830)
        self.assertEqual(rec["pair"][0][-2:], rec["pair"][1][-2:])

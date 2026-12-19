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

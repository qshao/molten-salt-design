import unittest
import numpy as np
from models31 import ALL, change, activation, FEED, V
from phase31 import samples, EXACT, analyze, MM, ELEMENT, EXAMPLES
from checks31 import data


class Study(unittest.TestCase):
    def test_gibbs(self):
        for k in (
            "charge_3",
            "combined_3",
            "combined_3_cn",
            "wallM_3_cn",
            "cloud_1",
            "combinedM_mixed",
            "sharedM_mixed_cn",
        ):
            m = ALL[k]
            for x in (V, FEED):
                (g, h, c), u = change(m, x, 700.0)
                self.assertAlmostEqual(g, x @ u, places=6)
                delta = 0.000002

                def G(z):
                    return z.sum() * change(m, z / z.sum(), 700.0)[0][0]

                for j in np.eye(4):
                    du = (G(x + delta * j) - G(x - delta * j)) / (2 * delta)
                    self.assertAlmostEqual(du, j @ u, delta=0.001)
                plus, minus = [change(m, x, t)[0] for t in (700.05, 699.95)]
                self.assertAlmostEqual(
                    h, g - 700 * (plus[0] - minus[0]) / 0.1, delta=0.001
                )
                self.assertAlmostEqual(c, (plus[1] - minus[1]) / 0.1, delta=0.0001)

    def test_limits(self):
        for m in ALL.values():
            a, b = activation(m, V)
            self.assertTrue(0 <= a <= 1)
            self.assertAlmostEqual(b @ V, 0.0, places=10)
            if m.gate:
                self.assertAlmostEqual(
                    activation(m, np.array([0.5, 0.2, 0.3, 0]))[0], 0.0, places=10
                )
            y = np.array([0.4, 0, 0, 0.6])
            r, u = change(m, y, 750.0)
            np.testing.assert_allclose(r, 0, atol=1.0e-8)
            np.testing.assert_allclose(u[[0, 3]], 0, atol=1.0e-8)

    def test_inputs(self):
        self.assertEqual(len(samples()), 7)
        for a, b in samples().values():
            self.assertLess(abs(a @ (MM / ELEMENT) - 100), 0.07)
            self.assertTrue(min(b) > 0)
        self.assertAlmostEqual(analyze(EXACT)[3], 8.74931536, places=6)
        q = data("balance")[1]
        self.assertAlmostEqual(float(q["min_solid_nominal"]), 0.26238833, places=6)
        self.assertGreater(float(q["min_solid_hot_reference"]), 0.21)

    def test_screen(self):
        self.assertEqual(len(ALL), 91)
        self.assertEqual(sum(int(r["pass_PH"]) for r in data("screen")), 49)
        self.assertEqual(len(data("scores")), 51)
        for r in data("scores"):
            self.assertEqual((r["count"], r["ties"], r["host"]), ("70", "7", "30"))
            self.assertLess(float(r["drive_check"]), 0.003)

    def test_branch(self):
        rows = data("path")
        for k in EXAMPLES:
            q = [r for r in rows if r["model"] == k and r["batch"] == "INL"]
            self.assertTrue(np.all(np.diff([float(r["mole"]) for r in q]) >= -1e-7))
            self.assertLess(max(float(r["balance"]) for r in q), 1e-8)
            self.assertLess(max(float(r["spill"]) for r in q), 1e-4)
            self.assertGreater(min(float(r["curvature"]) for r in q), 0)
        a = next(
            q
            for q in rows
            if q["model"] == "trace" and q["batch"] == "INL" and q["T"] == "651.75"
        )
        self.assertAlmostEqual(float(a["mass"]), 0.22349617239391173, places=7)
        self.assertAlmostEqual(float(a["early"]), 52.878586763849526, places=6)

    def test_curves(self):
        for r in data("shape"):
            self.assertEqual(int(r["n"]), 736)
            self.assertGreater(float(r["min_Cp"]), 0)
            self.assertLess(float(r["max_skew"]), 0.00001)
            self.assertEqual(int(r["unstable"]) > 0, r["model"].startswith("wall"))

    def test_margins(self):
        for r in data("short"):
            w = sum(int(r[k]) for k in "V Li K LC hotN hotK upperCs lowerCs".split())
            self.assertEqual(w, 1000)
            self.assertAlmostEqual(
                float(r["margin"]),
                sum(float(r[k]) for k in ("liquid", "solid", "path")),
            )
            if float(r["low"]) >= 651.75:
                self.assertLess(float(r["margin"]), -20)
        for r in data("individual"):
            if r["best_with_pressure_33"]:
                self.assertLess(float(r["best_with_pressure_33"]), 0)

    def test_offset(self):
        for k in ("trace", "combined_3", "combined_3_cn", "FactSage"):
            q = [r for r in data("offset") if r["model"] == k]
            self.assertGreater(
                float(q[0]["lower_bracket"]), float(q[-1]["upper_bracket"])
            )


if __name__ == "__main__":
    unittest.main()

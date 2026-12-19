import unittest
import csv
from itertools import combinations
import numpy as np
from base30 import R, BG, HERE
from shell30 import states, Law, correction, shell, energies
from gates30 import V, TEST, laws, fixed, pressure
from audit30 import WEIGHTS, standards, shifts
from witness30 import trials


def read(file):
    with (HERE / "results" / (file + ".csv")).open() as f:
        return list(csv.DictReader(f))


class Study(unittest.TestCase):
    def test_counts(self):
        for z, octa in [(4, False), (6, False), (8, False), (6, True)]:
            n, ld, _ = states(z, octa)
            self.assertAlmostEqual(np.exp(ld).sum(), 4**z, places=7)
            self.assertTrue((n.sum(1) == z).all())
        self.assertEqual(len(trials()), 22)
        self.assertEqual(len(list(laws())), 181)
        self.assertTrue(all(c.model.count <= 10 for c in BG.values()))

    def test_baseline(self):
        a, b, _, _, cycle, _, m = fixed("trace", TEST, 661.2)
        np.testing.assert_allclose(
            [a, b, cycle, pressure(m)],
            [-475.238, -799.752, -256.406, 0.5200708],
            atol=0.001,
        )
        np.testing.assert_allclose(standards(TEST, 661.2, 732.5).shape, [33, 7])
        self.assertEqual(shifts(TEST, 661.2, 732.5).shape, (441, 7))

    def test_conservation_and_energy(self):
        for law in list(laws())[1:]:
            n, p, x, e = shell(law, V, TEST, True)
            self.assertAlmostEqual(p.sum(), 1.0, places=10)
            if law.mode != "free":
                np.testing.assert_allclose(p @ n, law.z * x, atol=1e-9)
                if law.mode == "balance":
                    ref = shell(
                        Law(law.key, law.z, "random", law.weighted), V, TEST, True
                    )[1]
                    g = shell(law, V, TEST)[0][0]
                    self.assertAlmostEqual(
                        p @ e + R * TEST * (p @ np.log(p / ref)), g, places=5
                    )
                    self.assertLessEqual(g, ref @ e + 1e-6)

    def test_gibbs_derivatives(self):
        for law in [
            Law("shared", 4, "free", True),
            Law("wall", 6, "random"),
            Law("shared+charge+vib", 6),
            Law("vector", 6, "balance", True),
            Law("wall", 8, "balance", True),
        ]:
            for proj in ["muggianu", "kohler"]:

                def calc(x, t):
                    return correction(law, x, t, proj)

                t = 710.0
                (g, h, cp), mu = calc(V, t)
                self.assertAlmostEqual(V @ mu, g, places=6)
                a, b = calc(V, t - 0.05)[0], calc(V, t + 0.05)[0]
                self.assertAlmostEqual(g - t * (b[0] - a[0]) / 0.1, h, delta=0.0002)
                self.assertAlmostEqual((b[1] - a[1]) / 0.1, cp, delta=0.00002)
                for u in np.eye(4):

                    def path(v):
                        return (1 + v) * calc((V + v * u) / (1 + v), t)[0][0]

                    eps = 0.000002
                    self.assertAlmostEqual(
                        (path(eps) - path(-eps)) / (2 * eps), mu @ u, delta=0.005
                    )

    def test_edge_and_pair_cancellation(self):
        for x in np.eye(4):
            for mode in ("random", "free", "balance"):
                b, mu = correction(Law("vector+charge+vib", mode=mode), x, 900.0)
                np.testing.assert_allclose(b, 0, atol=1.0e-8)
                self.assertAlmostEqual(mu @ x, 0.0, places=7)
        for law in [
            Law("wall"),
            Law("vector"),
            Law("shared+charge+vib", 4, "free", True),
        ]:
            for i, j in combinations(range(4), 2):
                x = 0.23 * np.eye(4)[i] + 0.77 * np.eye(4)[j]
                for proj in ["kohler", "muggianu"]:
                    bulk, mu = correction(law, x, TEST, proj)
                    np.testing.assert_allclose(bulk, 0, atol=1.0e-8)
                    np.testing.assert_allclose(mu[[i, j]], 0, atol=1.0e-8)
        for proj in ["kohler", "muggianu"]:
            for key in ["pair", "fixed", "uniform"]:
                v, mu = correction(Law(key, mode="random"), V, TEST, proj)
                np.testing.assert_allclose(v, 0, atol=1.0e-8)
                np.testing.assert_allclose(mu, 0, atol=1.0e-8)

    def test_vibration(self):
        for r in read("bounds"):
            n, ld, e = energies(int(r["Z"]), "vib", float(r["T"]))
            self.assertGreaterEqual(e[0].min(), -1e-8)
            self.assertLess(e[0].max(), float(r["ceiling"]))
            self.assertLess(float(r["maxBond"]), 0.038)

    def test_tables(self):
        r = read("scores")
        self.assertEqual(len(r), 12)
        self.assertTrue(
            all(int(v["count"]) == 70 and float(v["drive_check"]) < 0.003 for v in r)
        )
        self.assertAlmostEqual(float(r[0]["rms"]), 20.46099367, places=5)
        rr = read("shape")
        self.assertTrue(
            all(float(v["lowCp"]) > 0 and float(v["skew"]) < 1e-5 for v in rr)
        )
        self.assertEqual([int(v["unstable"]) for v in rr[-2:]], [48, 88])

    def test_certificates(self):
        for group in WEIGHTS:
            a = next(v for v in read("integer") if v["group"] == group)
            b = next(
                v
                for v in read("tangent")
                if v["group"] == group
                and v["test"] == "both"
                and int(v["gas"]) == int(group == "union")
            )
            self.assertLess(float(a["upper"]), -20)
            self.assertAlmostEqual(float(a["upper"]), float(b["upper"]), delta=0.03)
        self.assertLess(max(float(v["best"]) for v in read("individual")), 0.0)
        self.assertEqual(sum(int(v["joint_count"]) > 0 for v in read("gates")), 2)


if __name__ == "__main__":
    unittest.main()

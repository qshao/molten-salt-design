import unittest
import numpy as np
from numpy.testing import assert_allclose
from ladder35 import ANIONS, CODE, RULES, R, read, state, PHASES, composition, coupling
from motifs35 import cell, sites
from validation35 import HARD, SOFT
from tree35 import ALL, resolve


class TestPhysics(unittest.TestCase):
    def test_inputs(self):
        self.assertEqual(len(ALL), 140)
        self.assertEqual(
            [len(q["system"]) for q in PHASES[:20]], [2] * 12 + [3] * 7 + [4]
        )
        for q in PHASES:
            self.assertAlmostEqual(composition(q).sum(), 1.0)
        rows = read("systems")
        self.assertEqual(len({r["salts"] for r in rows}), 30)
        self.assertEqual(sum(q["source"] == "unscored" for q in rows), 2)
        self.assertEqual(sum(bool(q["error2"]) for q in rows), 20)

    def test_solvers(self):
        x = np.array([0.4, 0.1, 0.3, 0.2])
        for a in ANIONS:
            for rule in RULES + [HARD, SOFT]:
                q = state(CODE, a, x, 850.0, rule)
                v = cell(CODE, a, x, 850.0, rule, 2)
                for i in [0, 1, 2, 4]:
                    assert_allclose(q[i], v[i], atol=1e-7)
                assert_allclose(q[3].ravel(), v[3], atol=1e-10)

    def test_limits(self):
        for a in ANIONS:
            for n in [2, 3]:
                for s in CODE:
                    _, g, h, _, c = cell(s, a, [1], 950.0, HARD, n)
                    assert_allclose([g, h], 0.0, atol=1e-8)
                    self.assertTrue(0 < c < 1)
                x = np.array([0.33, 0.12, 0.55])
                mu, g, h, *_ = cell("LNK", a, x, 950.0, RULES[0], n)
                assert_allclose(mu, R * 950 * np.log(x))
                assert_allclose([g, h], 0.0, atol=1e-8)
                v = cell("LK", a, [0.6, 0.4], 950.0, HARD, n)
                w = cell("LNK", a, [0.6 - 1e-10, 1e-10, 0.4], 950.0, HARD, n)
                assert_allclose(v[1:3], w[1:3], atol=1e-4)
                assert_allclose(
                    cell("KL", a, [0.4, 0.6], 950.0, HARD, n)[0][::-1], v[0]
                )

    def test_thermodynamics(self):
        x = np.array([0.55, 0.15, 0.3])
        d = np.array([1.0, 0.0, -1.0])
        for n in [2, 3]:

            def at(u, t=900.0):
                return cell("LKC", "Cl", x + u * d, t, HARD, n)

            mu, g, h, p, _ = at(0.0)
            eps = 1e-5
            dm = (at(eps)[0] - at(-eps)[0]) / (2 * eps)
            N = sites(n, 3)[1]
            mat = (N.T * p) @ N
            assert_allclose(dm, n * R * 900 * np.linalg.solve(mat, d), rtol=1e-7)
            assert_allclose(x @ dm, 0.0, atol=1.0e-4)
            assert_allclose(
                g - 900 * (at(0.0, 900.02)[1] - at(0.0, 899.98)[1]) / 0.04, h, atol=1e-4
            )
            assert_allclose(np.exp(n * mu[0] / (900 * R)), p[0])
            self.assertGreaterEqual(p[0], max(n * x[0] - n + 1, 0.0) - 1e-10)

    def test_edges(self):
        for q in PHASES[:12]:
            s, a = q["system"], q["anion"]
            for rule in ALL:
                assert_allclose(
                    coupling(s, a, rule), coupling(s, a, resolve(s, a, rule))
                )
        self.assertEqual(resolve("LK", "F", HARD)[1], "screen")
        self.assertEqual(resolve("LK", "Cl", HARD)[1], "relax")

    def test_no_held_target_use(self):
        from unittest.mock import patch
        from tree35 import matrices, evaluate

        data = matrices(2)
        base = evaluate(2)[1]
        data[0][:, [1, 7]] = 1e9
        for e in data[1:]:
            e[:] = 1e9
        with patch("tree35.matrices", return_value=data):
            altered = evaluate(2)[1]

        def rules(rows):
            return [v[5] for v in rows if v[4] == "LK"]

        self.assertTrue(rules(base))
        self.assertEqual(rules(base), rules(altered))

    def test_exchange(self):
        for q in read("exchange"):
            y = float(q["F_given_i"])
            self.assertAlmostEqual(y + float(q["F_given_j"]), 1.0)
            self.assertAlmostEqual(y + float(q["Cl_given_i"]), 1.0)
            self.assertAlmostEqual(
                float(q["deltaG"]) + 2 * float(q["z"]) * R * 1300 * np.log(y / (1 - y)),
                0.0,
            )

    def test_grid(self):
        rows = read("stability")
        self.assertEqual(len(rows), 120)
        for q in rows:
            self.assertLess(float(q["max_balance"]), 1e-11)
            self.assertLess(float(q["max_H_check"]), 1e-3)
            self.assertGreater(float(q["min_Cp_proxy"]), 0)
            if q["min_eigen"]:
                self.assertGreater(float(q["min_eigen"]), 0)
            self.assertEqual((q["min_cross"], q["max_cross"]), ("1", "1"))

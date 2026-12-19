"""Recompute identities and verify archived fold and scenario results."""

import unittest
from dataclasses import replace
import numpy as np
from network34 import (
    g,
    sc,
    bd,
    TREES,
    model,
    installed,
    read,
    contrast,
    WEIGHT,
    nodes,
    STRUCTURES,
)
from selection34 import datasets, select, metrics
from audit34 import EDGES
from shell_entropy import DESCRIPTORS
from audit30 import batch


class Checks(unittest.TestCase):
    def test_endpoints_and_units(self):
        self.assertEqual(len(STRUCTURES), 126)
        self.assertEqual(len(g.TREES), 288)
        with installed():
            self.assertEqual(len(sc.TREES), 631)
            for j in range(127):
                m = model(j)
                x = np.array([0.41, 0, 0, 0.59])
                b, u = g.residual(m, x, 900.0)
                np.testing.assert_allclose(b, 0.0)
                np.testing.assert_allclose(u[[0, 3]], 0.0)
        self.assertEqual(len(g.TREES), 288)
        np.testing.assert_allclose(contrast(13 * g.D**-2), WEIGHT["field"])
        np.testing.assert_allclose(contrast(np.ones(4)), 0.0)

    def test_thermo(self):
        x = np.array([0.23, 0.11, 0.37, 0.29])
        with installed():
            for j in range(1, 127):
                q = model(j)

                def val(y, t):
                    return g.residual(q, y / y.sum(), t)[0] * y.sum()

                t = 755.0
                b, u = g.residual(q, x, t)
                self.assertAlmostEqual(x @ u, b[0], places=7)
                for v in np.eye(4):
                    h = 2e-6
                    self.assertAlmostEqual(
                        (val(x + h * v, t) - val(x - h * v, t))[0] / (2 * h),
                        v @ u,
                        delta=2e-4,
                    )
                v = np.array([0.2, -0.7, 0.1, 0.4])
                self.assertLess(
                    abs(
                        x
                        @ (
                            g.residual(q, x + h * v, t)[1]
                            - g.residual(q, x - h * v, t)[1]
                        )
                    )
                    / (2 * h),
                    1e-4,
                )
                dg, dh, _ = (val(x, t + 0.03) - val(x, t - 0.03)) / 0.06
                self.assertAlmostEqual(b[0] - t * dg, b[1], delta=1e-4)
                self.assertAlmostEqual(dh, b[2], delta=1e-5)
                self.assertGreaterEqual(b[2], -1e-12)

    def test_control(self):
        with installed():
            for j in range(1, 127):
                for f in range(3):
                    q = TREES[nodes(j, "equal")[f]]
                    a, b = g.leaf(f, q.a, 900.0)[0], g.leaf(f, q.b, 900.0)[0]
                    expected = (
                        (a + b) / 2
                        if q.regime == "fixed"
                        else -900
                        * g.R
                        * np.log(
                            (np.exp(-a / (900 * g.R)) + np.exp(-b / (900 * g.R))) / 2
                        )
                    )
                    self.assertAlmostEqual(expected, q.energy(f, 900.0)[0], places=8)

    def test_family_holdout(self):
        mode, base, e, d, f, labs = next(datasets(read("predictions"), "S5"))
        allowed = np.array(
            [int(r["pass"]) for r in read("eligible") if r["mode"] == mode], bool
        )
        for split, group in [("curve", labs), ("system", np.array(g.SYS)[f])]:
            hold = np.zeros(len(f))
            for k in np.unique(group):
                train = group != k
                scrambled = e.copy()
                scrambled[:, ~train] = np.nan
                j = select(scrambled, train, allowed, labs, "pooled")
                row = next(
                    q
                    for q in read("folds")
                    if q["cut"] == "S5"
                    and q["mode"] == mode
                    and q["policy"] == "pooled"
                    and q["split"] == split
                    and q["block"] == k
                )
                self.assertEqual(j, int(row["id"]))
                hold[~train] = e[j, ~train]
            line = next(
                q
                for q in read("scores")
                if q["mode"] == mode
                and q["policy"] == "pooled"
                and q["cut"] == "S5"
                and q["split"] == split
            )
            np.testing.assert_allclose(
                metrics(hold), [float(line[k]) for k in ("rms", "peak")]
            )
        for row in read("validation"):
            self.assertEqual(
                (int(row["n"]), int(row["ties"]), int(row["cp"])), (70, 7, 51)
            )
            self.assertLess(float(row["drive"]), 1e-5)

    def test_binary(self):
        k = DESCRIPTORS["screen"][4] / DESCRIPTORS["screen"][1]
        m = replace(g.MAIN, nc="zero_trans_screen").crust("NC").model
        self.assertGreater(1 - (k - 1) ** 2 / (4 * k), 0.81)
        for z in (0.24, 0.4, 0.5, 0.75):
            x = np.array([z, 1 - z])
            for t in [800.0, 1080.0]:
                a = m.build(x, second=True)
                np.testing.assert_allclose(
                    a.bulk(t),
                    [
                        g.R * t * (np.log(z + (1 - z) * k) - (1 - z) * np.log(k)),
                        0.0,
                        0.0,
                    ],
                    atol=1.0e-8,
                )
                self.assertAlmostEqual(
                    a.curvature(t),
                    1 - z * (1 - z) * (k - 1) ** 2 / (z + (1 - z) * k) ** 2,
                    delta=2.0e-5,
                )

    def test_archived_shifts(self):
        x = np.tile([0.33, 0.21, 0.24, 0.22], (441, 1))
        t = np.full(441, 925.0)

        def mu(nc):
            return batch(replace(g.MAIN, nc=nc), "LNKC").model.build(x).partials(t)[0]

        base = mu("SP")
        for nc in EDGES[1:]:
            shift = mu(nc) - base
            self.assertLess(np.max(np.ptp(shift, axis=0)), 1.0e-6)
            self.assertGreater(abs(shift).max(), 1.0)

    def test_witness(self):
        with installed():
            for row in read("expanded"):
                t = float(row["low"])
                h = float(row["high"])
                w = np.array(
                    [
                        float(row[k])
                        for k in "V Li K LC hotN hotK upperCs lowerCs".split()
                    ]
                )
                self.assertTrue((w >= 0).all())
                self.assertAlmostEqual(w.sum(), 1.0, places=8)
                a, b, c, d, s, u = bd.blocks(t, h)
                edge = []
                for nc in EDGES:
                    z = bd.vector(
                        replace(g.MAIN, nc=nc).crust("LNKC").model, t, h, 732.5
                    )
                    edge.append(np.r_[z, -z[-1]])
                full = np.array(
                    [
                        sum(p[i] for p, i in zip((b, c, d), nodes(j), strict=True))
                        for j in range(127)
                    ]
                )
                upper = (
                    max(full @ w) + max(np.array(edge) @ w) + max(s @ w) + max(u @ w)
                )
                self.assertAlmostEqual(upper, float(row["bound"]), places=7)
                if int(row["constraints"]) == 8:
                    self.assertLess(upper, 0)


if __name__ == "__main__":
    unittest.main()

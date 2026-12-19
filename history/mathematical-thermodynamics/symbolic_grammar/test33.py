"""Regression checks and independent numerical tests of the physical construction."""

import csv
from itertools import combinations
import unittest
import numpy as np
from grammar33 import (
    HERE,
    N,
    SYS,
    network,
    residual,
    read,
    MAIN,
    factor,
    GATES,
)
from bounds33 import blocks, discrete
from select33 import data, metrics, choose
from screen33 import panel


class Tests(unittest.TestCase):
    def test_thermodynamics(self):
        x = np.array([0.30, 0.19, 0.27, 0.24])
        h = 2.0e-6
        t = 725.0
        for j in range(N):
            m = network([j] * 3)

            def value(y, temp=t):
                return residual(m, y / y.sum(), temp)[0] * y.sum()

            b, u = residual(m, x, t)
            self.assertAlmostEqual(x @ u, b[0], places=7)
            for e in np.eye(4):
                d = (value(x + h * e)[0] - value(x - h * e)[0]) / (2 * h)
                self.assertAlmostEqual(d, u @ e, delta=0.0005)
            v = np.array([1.0, -1.0, 0.0, 0.0])
            du = residual(m, x + h * v, t)[1] - residual(m, x - h * v, t)[1]
            self.assertLess(abs(x @ du) / (2 * h), 0.0005)
            plus, minus = value(x, t + 0.05), value(x, t - 0.05)
            self.assertAlmostEqual(
                b[0] - t * (plus[0] - minus[0]) / 0.1, b[1], delta=0.001
            )
            self.assertAlmostEqual((plus[1] - minus[1]) / 0.1, b[2], delta=0.00001)

    def test_limits(self):
        for i, j in combinations(range(4), 2):
            x = 0.27 * np.eye(4)[i] + 0.73 * np.eye(4)[j]
            for gate in GATES:
                for f in range(3):
                    b, u = factor(f, gate, x)
                    self.assertEqual(b, 0.0)
                    np.testing.assert_allclose(u[[i, j]], 0, atol=1e-12)
        self.assertEqual(network([213, 149, 214]).crust("LNKC").model.count, 10)
        self.assertTrue(
            np.all(
                np.diff([float(r["r_bohr"]) for r in read("descriptors")], axis=0) > 0
            )
        )
        for f, s in enumerate(SYS):
            a = np.array([0.23, 0.33, 0.44])
            x = np.zeros(4)
            x[["LNKC".index(k) for k in s]] = a
            m = network([213, 149, 214])
            for t in [650.0, 900.0]:
                np.testing.assert_allclose(
                    m.crust(s).model.build(a).bulk(t)
                    - MAIN.crust(s).model.build(a).bulk(t),
                    residual(m, x, t)[0],
                    atol=1e-9,
                )

    def test_archive(self):
        with (HERE.parent / "statistical_network/results/panels.csv").open() as f:
            rows = list(csv.DictReader(f))
        p = read("predictions")
        for i, s in enumerate(SYS):
            for cut in ["printed", "S5"] if i == 0 else ["printed"]:
                u = [
                    r
                    for r in rows
                    if r["name"] == "fixed" and r["sys"] == s and r["cut"] == cut
                ]
                v = [
                    r
                    for r in p
                    if r["system"] == s and r["id"] == "0" and r["cut"] == cut
                ]
                self.assertEqual(len(v), len([q for q in panel(i) if q[2] == cut]))
                for a, b in zip(u, v, strict=True):
                    for k in ("a", "b", "c", "T"):
                        self.assertAlmostEqual(float(a[k]), float(b[k]), places=7)
                    self.assertAlmostEqual(
                        float(a["prediction"]), float(b["predicted"]), delta=1.0e-6
                    )

    def test_split(self):
        base, e, d, f, labels = data(read("predictions"), "S5")
        rows = read("held")
        for method in ("tree_system", "tree_shared", "tree_local"):
            keys = [r for r in rows if r["method"] == method and r["cut"] == "S5"]
            self.assertEqual(len({(r["system"], r["row"]) for r in keys}), 70)
            selected = next(
                r for r in read("scores") if r["method"] == method and r["cut"] == "S5"
            )
            np.testing.assert_allclose(
                metrics(np.array([float(k["residual"]) for k in keys])),
                [float(selected[k]) for k in ("rms", "peak")],
            )
        allowed = np.zeros(N, bool)
        for row in read("preflight"):
            if row["eligible"] == "1" and row["LNC"] == row["LKC"] == row["NKC"]:
                allowed[int(row["LNC"])] = True
        for j, s in enumerate(SYS):
            train = f != j
            altered = e.copy()
            altered[~np.broadcast_to(train, e.shape)] = np.nan
            k = choose(altered, train, allowed)
            self.assertEqual(
                {
                    int(r["id"])
                    for r in rows
                    if r["method"] == "tree_system"
                    and r["system"] == s
                    and r["cut"] == "S5"
                },
                {k},
            )

    def test_pruning(self):
        rng = np.random.default_rng(29)
        for n in [6, 8]:
            a, b, c, d, s, u = parts = [
                rng.normal(size=(i, n)) for i in (1, 5, 6, 7, 8, 9)
            ]
            allvals = (
                a
                + b[:, None, None, None, None, :]
                + c[:, None, None, None, :]
                + d[:, None, None, :]
                + s[:, None, :]
                + u
            )
            self.assertAlmostEqual(allvals.min(-1).max(), discrete(parts)[0], places=10)

    def test_independent_exclusion(self):
        # Fix the middle expression. Each nonnegative witness must exclude
        # every eligible LNC and NKC alternative, even with independent paths.

        a, b, c, d, s, u = blocks(651.75, 671.2)
        table = read("physics")

        def keep(v, sys):
            return v[
                [int(r["id"]) for r in table if r["system"] == sys and int(r["stable"])]
            ]

        b, c, d = [keep(q, k) for q, k in zip([b, c, d], SYS, strict=True)]
        self.assertEqual(len(b) * len(c) * len(d), 15794415)
        upper = []
        for v, row in zip(c, read("certificates"), strict=True):
            parts = [a + v, b, d, s, u]
            w = np.array(
                [float(row[k]) for k in "V Li K LC hotN hotK upperCs lowerCs".split()]
            )
            self.assertAlmostEqual(w.sum(), 1.0)
            self.assertGreaterEqual(w.min(), 0)
            upper.append(sum((q @ w).max() for q in parts))
            self.assertAlmostEqual(upper[-1], float(row["bound"]), places=7)
        self.assertLess(max(upper), -8.5)

    def test_discrete_winner(self):
        row = read("discrete")[0]
        a, b, c, d, s, u = blocks(651.75, 671.2)
        ids = [int(row[k]) for k in SYS]
        from audit30 import vector

        v = vector(network(ids).crust("LNKC").model, 651.75, 671.2, 732.5)
        margin = np.r_[v, -v[-1]] + s[int(row["solid"])] + u[int(row["path"])]
        self.assertAlmostEqual(margin.min(), float(row["best"]), places=7)
        self.assertLess(margin.min(), -4.7)


if __name__ == "__main__":
    unittest.main()

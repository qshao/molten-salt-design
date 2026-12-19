"""Numerical and algebraic audit independent of model selection."""

import unittest
import numpy as np
from scipy.special import xlogy
from base29 import R, read
from nodes29 import NETS, cell
from benchmark import ALL
from controls29 import Reference
from pathscores import MAIN
from separation import FAMILY, REFS, N, batch, support, Y
from vapor28 import U, T, feed, infer
from plane28 import X
from dataclasses import replace
from numpy.testing import assert_allclose as close


class Tests(unittest.TestCase):
    def test_generator(self):
        for name, q in ALL.items():
            with self.subTest(name=name):
                m = q.crust("LNKC").model
                x = np.array([0.385, 0.125, 0.27, 0.22])
                t = 807.0
                b = m.build(x, True)
                v = b.bulk(t)
                p = b.partials(t)
                close(p @ x, v, atol=2.0e-8)
                f = lambda s: b.partials(s)
                diff = (f(t + 0.01) - f(t - 0.01)) / 0.02
                close(p[0] - t * diff[0], p[1], atol=0.0002)
                close(diff[1], p[2], atol=2.0e-6)
                for d in np.eye(4)[:3] - np.eye(4)[3]:

                    def test(z):
                        return m.build(x + z * d)

                    h = 0.000002
                    close(
                        (test(h).bulk(t) - test(-h).bulk(t)) / (2 * h),
                        p @ d,
                        atol=5.0e-5,
                    )
                    cur = (test(h).partials(t)[0] - test(-h).partials(t)[0]) / (2 * h)
                    close(d @ cur, d @ b.hessian(t) @ d, atol=0.0006)
                    close(cur @ x, 0, atol=0.0002)

    def test_edges(self):
        for q in ALL.values():
            m = q.crust("LNKC").model
            for k in ["LN", "LK", "NK", "LC", "NC", "KC", "LKC", "LNK", "NKC", "LNC"]:
                i = ["LNKC".index(a) for a in k]
                x = np.arange(1.0, len(i) + 1)
                x /= sum(x)
                y = np.zeros(4)
                y[i] = x
                a = m.build(y)
                b = q.crust(k).model.build(x)
                close(a.bulk(851.0), b.bulk(851.0), atol=1e-6)
                close(a.partials(851.0)[:, i], b.partials(851.0), atol=1e-6)

    def test_partition(self):
        z = np.linspace(0.0001, 0.9999, 188)
        h = np.arange(5)
        t = 650.0
        for *_, E, F in NETS["conserve_strain"].crust("LNKC").model.cells():
            fixed, free, locked = [
                cell(z, t, E, F, mode)[0] for mode in ("fixed", "free", "conserve")
            ]
            assert (free[0] <= locked[0] + 1e-8).all() and (
                locked[0] <= fixed[0] + 1e-8
            ).all()
            y = cell(z, t, E, F, "conserve")[4]

            def bern(u):
                return [1, 4, 6, 4, 1] * u[:, None] ** h * (1 - u[:, None]) ** (4 - h)

            e = np.where(h == 0, E, F)
            p = bern(y) * np.exp(-e / (R * t))
            p /= p.sum(1, keepdims=True)
            close(p @ h, 4 * z, atol=1e-10)
            close(
                p @ e + R * t * (p * np.log(p / bern(z))).sum(1), locked[0], atol=1e-8
            )
            q = (
                p @ e**2
                - (p @ e) ** 2
                - (p @ (e * h) - (p @ e) * 4 * z) ** 2 / (p @ (h * h) - (4 * z) ** 2)
            )
            close(q / (R * t * t), locked[2], atol=1.0e-8)

    def test_pair(self):
        b = Reference("D9").crust("KC").model.build([0.43, 0.57])
        t = 902.0
        _, _, P = b.solve(t)
        p = P * b.x[:, None]
        close(p.sum(1), b.x)
        close(p[0, 1] ** 2 / (p[0, 0] * p[1, 1]), np.exp(-(650 + 0.3 * t) / (R * t)))
        close(
            3
            * (
                (p * b.E).sum()
                - t * (p * b.S).sum()
                + R * t * (p * np.log(p / np.outer(b.x, b.x))).sum()
            ),
            b.bulk(t)[0],
            atol=1e-6,
        )
        a = next(r for r in read("KC") if r["name"] == "D9" and r["ref"] == "D")
        close(float(a["T"]), 902.3, atol=0.2)
        close(float(a["xCs"]), 0.57, atol=0.002)

    def test_reference(self):
        x = feed(np.array([0.043, 0.1, 0.25]))
        for t in [620.0, 900.0, 1200.0]:
            v = MAIN.crust("LNKC").model.build(x, True)
            r = NETS["fixed"].crust("LNKC").model.build(x, True)
            close(v.partials(t), r.partials(t), atol=2e-6)
            close(v.curvature(t), r.curvature(t), atol=2e-8)
        a = [r for r in read("robust") if r["name"] == "fixed"][0]
        assert int(a["joint"]) == 332
        assert sum(int(a["multi"]) for a in read("shape")) == 0
        assert (
            min(
                float(a["exposed_K"])
                for a in read("shape")
                if a["model"] == "fixed_strain"
            )
            < 0
        )

    def test_rounded_certificate(self):
        # Individually recompute *every* vertex, including all archived shifts.
        t = 659.15
        c = MAIN.crust("LNKC")
        off = support(c, t)[0]
        x = np.array([0.44, 0.085, 0.315, 0.16])
        Umax = infer(0.538)[-1]
        worst = -np.inf
        other = -np.inf
        from separation import solidcases
        from cycle29 import pure_plane

        z = 0.035
        y = (1 - z) * X + np.eye(4)[1] * z
        h = 661.2
        scale = (1 - z) * t / h
        shift = max(
            y @ (g - off)
            - scale * pure_plane(replace(MAIN, reference=r, middle=k).crust("LNKC"), h)
            for r, k, ss, g, *_ in solidcases(t)
            if ss != "absent"
        )
        cycle = -np.inf
        for j, (name, q) in enumerate((FAMILY | REFS).items()):
            if name in NETS:
                c = q.crust("LNKC")
                m = replace(c.model, parent=batch(MAIN, "LNKC").model)
            elif j < 68:
                m = batch(q, "LNKC").model
            else:
                m = q.crust("LNKC").model
            n = N if j < 68 else 1
            p = m.build(np.tile(feed(U), (n, 1))).partials(np.full(n, T))[0, :, -1]

            def gap(v):
                return (
                    v @ off
                    + R * t * xlogy(v, v).sum()
                    + m.build(np.tile(v, (n, 1))).bulk(np.full(n, t))[0]
                )

            if j < 49:
                worst = max(worst, np.max(gap(x) - 0.09118 * (p - Umax)))
            if name in NETS:
                c = q.crust("LKC")
                u = replace(c, model=replace(c.model, parent=batch(MAIN, "LKC").model))
            elif j < 68:
                u = batch(q, "LKC")
            else:
                u = q.crust("LKC")
            drive = u.prepare(np.tile(X[[0, 2, 3]], (n, 1)))(np.full(n, 671.2))[:, -1]
            assert u.phases[-1] == "LC"
            other = max(other, np.max(gap(Y) - 0.11448 * (p - Umax) - 0.24254 * drive))
            xx = X[[0, 2, 3]]
            tern = (
                u.model.build(np.tile(xx, (n, 1))).bulk(np.full(n, h))[0]
                + R * h * xlogy(xx, xx).sum()
            )
            cycle = max(cycle, np.max(gap(y) - scale * tern + shift))
        close(cycle, -132.282576, atol=2e-5)
        print("Direct certificates", worst, other, cycle)
        self.assertLess(worst, -291.0)
        self.assertLess(other, -52.0)


if __name__ == "__main__":
    unittest.main()

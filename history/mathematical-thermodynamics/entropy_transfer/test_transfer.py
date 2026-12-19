"""Independent consistency checks and integrity tests for this study."""

import unittest
from itertools import combinations
import csv
import numpy as np
from numpy.testing import assert_allclose
from base28 import R, OUT, IN, read, metrics
from path28 import axis, CENTRAL, fields
from pathscores import MAIN, TERM, PARAMS
from final28 import FAMILIES
from predict28 import predict
from junctions28 import candidate
from induction import ht, core, AMP
from enclose import entropy, profile
from binary import liquidus
from transfer28 import at_tie, START
from phase_reference import fusion, compound_d, compound_sp
from solid import harmonic
from lattice import vibration
from competition import branch, highest, redlich, conf
from vapor28 import feed, pure, T, U, W, P, infer
from vapor_limit import needed, limit
from window28 import ceiling, along
from plane28 import X, N, plane, stress, cost, T3
from solid_limit import required_y, mu_s
from portion28 import EXACT, MM
from scipy.special import xlogy


def rows(file, **q):
    return [r for r in read(file) if all(r[k] == v for k, v in q.items())]


def key(case="trace"):
    return dict(
        size="common", scope="bath", gate=case, response=TERM, ref="SP", middle="carry"
    )


def diff(f, t, h):
    return (f(t - 2 * h) - 8 * f(t - h) + 8 * f(t + h) - f(t + 2 * h)) / (12 * h)


class Thermodynamics(unittest.TestCase):
    def test_scalars(self):
        for t in (590.0, 737.0, 900.0, 1024.0, 1190.0, 1330.0):
            for g in [
                lambda v: axis(v, CENTRAL),
                lambda v: core("rotor", v),
                compound_d,
                *(lambda v, i=i: fusion(i, v, "D") for i in range(5)),
                *(lambda v, i=i: fusion(i, v) for i in range(5)),
            ]:
                G, H, C = g(t)
                a, b, _ = diff(g, t, 0.02)
                assert_allclose([G - t * a, b], [H, C], rtol=3.0e-8, atol=2.0e-5)

    def test_integrals(self):
        for j in (3, 4):
            t = np.array([303.0, 675.0, 703.0, 741.0, 865.0, 1299.0])
            g, h, cp = harmonic(j, t)
            assert_allclose([g, h, cp], vibration(j, t), rtol=5.0e-7, atol=2.0e-6)
            assert_allclose(diff(lambda z: harmonic(j, z), t, 0.05)[1], cp, atol=2.0e-8)
            assert_allclose(
                diff(lambda z: compound_sp(j, z), t, 0.07)[1], 0, atol=1.0e-8
            )

    def test_anchors_and_continuity(self):
        for j in (3, 4):
            tb, th = ht.REF[j]
            for law in ("legacy", "vector", "root"):
                e = candidate(j, law, "noise", "retain" if j == 3 else "screen_axial")
                x = np.array([0.01, 0.28, 0.4, 0.57, 0.995])
                assert_allclose(e.excess(x)(th)[1], ht.prior(j, x, th)[1], atol=1.0e-7)
                d = e.probe(0.5)(tb)[2]
                assert_allclose(d, ht.fusion(j, tb)[2], atol=1.0e-7)
                assert_allclose(e.excess(np.array([0.0, 1.0]))(th), 0.0, atol=1.0e-9)
                y = diff(lambda t: np.stack(e.excess(x)(t)), 852.0, 0.07)
                G, H, C = e.excess(x)(852.0)
                assert_allclose(G - 852 * y[0], H, atol=2.0e-6)
                assert_allclose(y[1], C, atol=1.0e-6)

    def test_entropy_expression(self):
        p = profile(4)[0]
        x = np.array([0.02, 0.31, 0.43, 0.53, 0.87, 0.999])
        q, a, b = entropy(4, "legacy", "noise", "screen_axial")
        tb = ht.REF[4][0]
        e = candidate(4, "legacy", "noise", "screen_axial")
        g = e.excess(x)(tb)[0]
        assert_allclose(g, p(x) * (-4039.0625) + tb * q(x)[0], atol=1.0e-7)
        assert_allclose(diff(lambda v: q(v)[1], x, 1.0e-4), a(x) / b(x), atol=1.0e-7)
        self.assertAlmostEqual(AMP["pim_bare"][4], 3.309576245, places=7)

    def test_energy_partials(self):
        rng = np.random.default_rng(288)
        x = rng.dirichlet([3.0] * 4, 10)
        for name in ("trace", "fixed", "pair", "contrast", "double", "dipole"):
            m = FAMILIES[name].crust("LNKC").model
            b = m.build(x, True)
            for t in (613.0, 800.0, 1103.0, 1325.0):
                g = b.bulk(t)
                v = b.partials(t)
                assert_allclose((v * x).sum(-1), g, atol=1.0e-7)
                dv = diff(b.partials, t, 0.05)
                assert_allclose(v[0] - t * dv[0], v[1], atol=1.0e-5)
                assert_allclose(dv[1], v[2], atol=1.0e-7)
                for i in (0, 1, 2, 3):

                    def total(z):
                        y = x + np.eye(4)[i] * z
                        return (1 + z) * m.build(y / (1 + z)).bulk(t)

                    assert_allclose(
                        diff(total, 0.0, 0.00002), v[..., i], atol=1.0e-5, rtol=1.0e-7
                    )

    def test_hessian(self):
        x = np.array(
            [[0.13, 0.21, 0.45, 0.21], [0.44, 0.08, 0.28, 0.2], [0.44, 0.1, 0.42, 0.04]]
        )
        for name in ("trace", "double", "pair", "contrast"):
            m = FAMILIES[name].crust("LNKC").model
            b = m.build(x, True)
            for t in (659.15, 1091.0):
                H = (
                    np.einsum("i,ijkl->jkl", fields(m, t)[0], b.hess)
                    + b.chain.calc(t)[2]
                )
                assert_allclose(H, H.swapaxes(-1, -2), atol=2.0e-7)
                for u in np.eye(4)[:-1] - np.eye(4)[-1]:
                    deriv = diff(
                        lambda z: m.build(x + z * u).partials(t)[0], 0.0, 0.0001
                    )
                    assert_allclose(
                        deriv, (np.eye(4) - x[:, None, :]) @ H @ u, atol=0.003
                    )
                    assert_allclose((x * deriv).sum(axis=1), 0.0, atol=0.0001)

    def test_project(self):
        rng = np.random.default_rng(12)
        for name in ("trace", "pair", "contrast", "double"):
            q = FAMILIES[name]
            parent = q.crust("LNKC").model
            for n in [2, 3]:
                for idx in combinations(range(4), n):
                    k = "".join("LNKC"[i] for i in idx)
                    m = q.crust(k).model
                    a = rng.dirichlet([2.0] * n, 4)
                    z = np.zeros((4, 4))
                    z[:, idx] = a
                    b = parent.build(z)
                    c = m.build(a)
                    for t in (661.55, 890.0, 1252.0):
                        assert_allclose(b.bulk(t), c.bulk(t), atol=1.0e-7)
                        assert_allclose(
                            b.partials(t)[..., idx], c.partials(t), atol=2.0e-6
                        )

    def test_binary_engine(self):
        x = np.linspace(0.025, 0.975, 33)
        for k in ("LC", "LR"):
            from transfer28 import Trial

            c = MAIN.crust(k) if k == "LC" else Trial("vec").crust(k, "kohler")
            a, b = liquidus(c.edge, x)[:2]
            u, j = highest(c.prepare(np.stack((x, 1 - x), -1)), lo=550.0, scan=True)[:2]
            assert_allclose(a, u, atol=2.0e-5)
            assert_allclose(j, b)

    def test_branch(self):
        for t in (550.0, 878.0, 1300.0, 1400.0):
            v = np.linspace(-50000, 50000, 17)
            y = np.linspace(0, 1, 20001)
            best = np.max(y * v[:, None] - R * t * conf(y) - redlich(y), axis=-1)
            z = np.maximum(*[branch(v, t, key)[1] for key in ("Cs", "K")])
            self.assertGreaterEqual((z - best).min(), -1.0e-6)
            self.assertLess((z - best).max(), 0.5)

    def test_ties(self):
        for k in ("LNK", "LNC", "LKC", "NKC", "LNKC"):
            c = MAIN.crust(k)
            for branch0, *_ in START[k]:
                labels, z, status = at_tie(c, branch0)
                self.assertEqual(status, "ok")
                assert_allclose(z["solids"].T @ z["amounts"], z["x"], atol=1.0e-8)
                assert_allclose(
                    c.prepare(z["x"])(z["t"])[[c.phases.index(i) for i in labels]],
                    0,
                    atol=1.0e-5,
                )
                self.assertLess(z["spill"], 0.0)
                if k == "LNKC" and branch0 == "light":
                    mu, A, b, spill = plane(c, z["t"])
                    assert_allclose(A, z["solids"], atol=1.0e-7)
                    self.assertGreater(b.min(), 0.0)
                    self.assertLess(spill, 0.0)

    def test_drive_heat(self):
        for k, x in [("LNKC", feed(0.1)), ("NKC", np.array([0.25, 0.3, 0.45]))]:
            c = MAIN.crust(k)
            d = c.prepare(x)
            for t in (659.0, 900.0):
                a, s, h = d(t, True)
                assert_allclose(a - t * diff(d, t, 0.15), h, atol=2.0e-5)
                assert_allclose(s.sum(-1), 1.0)

    def test_equivalent_gas(self):
        for pr, n in (("piecewise", 2), ("piecewise", 0), ("first", 1), ("thesis", 0)):
            a, b = pure(T, pr)
            for p in (P - W, P, P + W):
                act, _, mu = infer(p, pr, n)
                self.assertAlmostEqual(act, U * np.exp(mu / (R * T)))
                self.assertAlmostEqual(a * act + n * b * act**2, p)

    def test_api(self):
        v = predict("LNKC", feed(0.043), 900.0)
        self.assertAlmostEqual(v["Cs_equivalent_Pa"], 0.5200708, places=6)
        self.assertEqual(v["coefficients"], 10)
        self.assertFalse(v["solid_favored"])
        self.assertTrue(predict("LK", [0.5, 0.5], 650.0)["solid_favored"])
        for k, x, t in [
            ("LN", [0.2, 0.7], 890.0),
            ("LR", [0.4, 0.6], 900.0),
            ("LC", [0.5, 0.5], 320.0),
            ("LK", [1.0, 0.0], 880.0),
        ]:
            with self.assertRaises(ValueError):
                predict(k, x, t)


class Limits(unittest.TestCase):
    def test_chord(self):
        c = MAIN.crust("LNKC")
        for t in (651.75, 659.15, 661.55, 663.95):
            delta, a, z, need, _ = stress(c, t, T3, 25000.0)
            q, v = ceiling(delta, a, t)
            # Verify bounds directly by resolving the original composition problem.
            s = np.unique(np.r_[np.linspace(0.0001, 0.9999, 10001), z, v])
            b = stress(c, t, T3, 25000.0, s)[4]
            self.assertAlmostEqual(s[np.argmax(b)], z)
            self.assertAlmostEqual(np.max(b), need, places=7)
            face, _, inc, ideal, total, y, *_ = cost(c, t, s)
            g = (1 - s) * delta + s * a + ideal * q
            self.assertAlmostEqual(g.min(), 0.0, places=6)
            self.assertAlmostEqual(s[np.argmin(g)], v)
            from plane28 import standard

            d = (
                y @ (standard(c, t) - plane(c, t)[0])
                + R * t * xlogy(y, y).sum(-1)
                + c.model.build(y).bulk(t)[0]
            )
            assert_allclose(d, total, atol=1.0e-7)
            assert_allclose(y[0], X * (1 - s[0]) + N * s[0])
            if t == 659.15:
                self.assertLess(face, -400)
                self.assertLess(inc[np.argmax(b)], need - 7000)
                self.assertGreater(along(c.model, t, s[::4]).min(), q)

    def test_partition(self):
        for a, b, t in [(1800.0, -10000.0, 659.0), (1950.0, -21000.0, 652.0)]:
            m = needed(U, a, b, t)
            k = m * R * t
            self.assertAlmostEqual(limit(U, a, k), b, places=6)
            v = U * np.exp(-b / k)
            self.assertGreater(v, U)
            z = np.unique(np.r_[np.linspace(0.043, 0.9999, 2001), v])
            kl = z * np.log(z / U) + (1 - z) * np.log((1 - z) / (1 - U))
            support = (1 - z) * a + z * b + k * kl
            self.assertAlmostEqual(support.min(), 0.0, places=6)
            self.assertAlmostEqual(z[np.argmin(support)], v)
        self.assertTrue(np.isinf(needed(U, 0.0, -500.0, 660.0)))

    def test_solid_constraint(self):
        for t in [703.15, 713.15, 723.15]:
            for f in [-494.0, -281.0, -140.0]:
                y = required_y(f, t)
                self.assertAlmostEqual(mu_s(y, t)[1], 2 * f, places=6)
                self.assertLess(0.6 * y, 0.1)
                self.assertLess(mu_s(0.325 / 0.6, t)[1], 2 * f)

    def test_mass(self):
        self.assertAlmostEqual(EXACT[-1] * MM[-1] / (EXACT @ MM), 0.1)
        for batch, y in (("INL", EXACT), ("S6", feed(0.1))):
            s = rows("melt_heat", model="trace", batch=batch)[0]
            rr = rows("melt_curve", model="trace", batch=batch)

            def col(k, idx=0):
                return np.array([float(r[k]) for r in rr[idx:]])

            t = col("T")
            self.assertGreater(np.diff(t).min(), 0.0)
            self.assertGreater(col("cp", 1).min(), 0.0)
            self.assertLessEqual(max(col("G") - col("Gs")), 1.0e-4)
            self.assertLessEqual(max(col("G") - col("Gl")), 1.0e-4)
            assert_allclose(
                col("early") + col("tail"), col("Hl") - col("Hs"), atol=1.0e-8
            )
            assert_allclose(
                np.diff(t) @ col("delta_cp", 1), col("H")[-1] - col("H")[0], atol=1.0e-8
            )
            z = at_tie(MAIN.crust("LNKC"), "light")[1]
            self.assertAlmostEqual(y[-1] / z["x"][-1], float(s["ratio"]), places=7)
            self.assertAlmostEqual(
                col("mass")[0], float(s["ratio"]) * (z["x"] @ MM) / (y @ MM), places=5
            )
            self.assertAlmostEqual(col("early")[0], float(s["latent"]), places=3)
            self.assertAlmostEqual(col("mass")[-1], 1.0, places=5)


class Results(unittest.TestCase):
    def test_tables(self):
        for folder in [IN, OUT]:
            for path in folder.glob("*.csv"):
                with path.open(newline="") as f:
                    r = csv.reader(f)
                    h = next(r)
                    self.assertEqual(len(h), len(set(h)), path)
                    self.assertGreater(len(h), 1)
                    n = 0
                    for row in r:
                        self.assertEqual(len(row), len(h), path)
                        n += 1
                    self.assertEqual(n == 0, path.name == "onset_failures.csv", path)

    def test_budget(self):
        for fn in ("path_compare", "path_grid", "path_shape", "final_ties"):
            self.assertLessEqual(max(int(r["count"]) for r in read(fn)), 10)
        for f in FAMILIES.values():
            for k in (
                "LN",
                "LK",
                "LC",
                "NK",
                "NC",
                "KC",
                "LNK",
                "LNC",
                "LKC",
                "NKC",
                "LNKC",
            ):
                self.assertLessEqual(f.crust(k).model.count, 10)

    def test_scaled(self):
        for name in ("fixed", "trace", "dipole"):
            q = key(name)
            r = rows("path_host", **q)
            self.assertEqual(len(r), 30)
            self.assertEqual(len(set(a["group"] for a in r)), 6)
            a = rows("path_compare", **q)[0]
            e = np.array(
                [(float(b["pred"]) - float(b["y"])) / float(b["width"]) for b in r]
            )
            assert_allclose(e, [float(b["z"]) for b in r], atol=1.0e-8)
            assert_allclose(
                metrics(e)[::4], [float(a["host_rms"]), float(a["host_max"])]
            )
            r = rows("path_grid", **q)
            self.assertEqual(len(r), np.size(PARAMS[0]))
            self.assertEqual(len(set((b["i"], b["j"]) for b in r)), 441)
            safe = [
                float(b["group_peak"]) <= 1
                and float(b["peak"]) <= 2
                and float(b["second"]) <= 1.5
                for b in r
            ]
            assert_allclose(safe, [float(b["pass"]) for b in r])
            if name == "trace":
                self.assertEqual(sum(safe), 332)
                self.assertTrue(
                    all(
                        abs(float(b["hot10"]) - 729.5) <= 3
                        and abs(float(b["p"]) - P) <= W
                        for b in r
                    )
                )
                self.assertTrue(all(float(b["onset"]) < 624.0 for b in r))

    def test_native(self):
        for tag in FAMILIES:
            for src in ("contacts", "panels_printed", "panels_S5"):
                a = rows("final_scores", model=tag, sys="all", data=src)[0]
                if src == "contacts":
                    b = [
                        r
                        for r in rows("final_contacts", model=tag)
                        if r["event"] != "cooling"
                    ]
                else:
                    b = [
                        r
                        for r in rows("final_panels", model=tag, type="upper")
                        if r["cut"] == (src[7:] if r["sys"] == "LNC" else "printed")
                    ]
                self.assertEqual(len(b), int(a["n"]))
                e = [
                    float(r["pred"]) - float(r["T" if src == "contacts" else "y"])
                    for r in b
                ]
                assert_allclose(
                    metrics(e),
                    [float(a[k]) for k in ("rms", "bias", "mae", "top3", "peak")],
                    atol=1.0e-7,
                )

    def test_bounds(self):
        self.assertLess(
            max(float(r["max_error"]) for r in read("simplex_cross")), 2.0e-8
        )
        self.assertGreaterEqual(
            min(float(r["remaining"]) for r in read("simplex_bound")), 0.077
        )
        self.assertGreater(min(float(r["cp_min"]) for r in read("positive")), 47.37)


class Quantum(unittest.TestCase):
    def test_independent_average(self):
        from electronic import states, correction, C0, W, A0
        from itertools import product

        assert_allclose(0.75 * A0 * A0 * W, C0)
        x = feed(0.043)
        idx = np.array(list(product(range(4), repeat=6)))
        omega, E = states(idx)
        self.assertGreater(omega.min(), 0.4)

        def raw(y):
            return np.prod(y[idx], axis=1) @ E

        eye = np.eye(4)
        pure = np.array([raw(z) for z in eye])

        def ex(y):
            return raw(y) - y @ pure

        v = ex(x)
        for i, j in combinations(range(4), 2):
            y = x * (eye[i] + eye[j])
            v -= y.sum() ** 2 * ex(y / y.sum())
        assert_allclose(
            v,
            [
                correction("LNKC", "liquid_soft_" + s, x, False)[0]
                for s in ("F", "coupled", "open", "pair", "zero", "beyond")
            ],
            atol=1.0e-7,
        )
        self.assertLess(abs(v[3]), 1.0e-7)
        self.assertAlmostEqual(v[5], v[4], places=6)

    def test_mixed_derivatives(self):
        from electronic import correction

        for k in ("liquid_soft_zero", "liquid_soft_coupled", "ion_bare_open"):
            x = np.stack((feed(0.1), feed(0.043)))

            def f(z):
                return correction("LNKC", k, z, True)

            a, b, c = f(x)
            for u in np.eye(4)[:-1] - np.eye(4)[-1]:
                for j, w in [(0, b @ u), (1, c @ u)]:
                    assert_allclose(
                        diff(lambda h: f(x + h * u)[j], 0.0, 0.0001), w, atol=2.0e-5
                    )

    def test_subsets(self):
        from quantum28 import CANDIDATES

        for name in ("liquid_soft_zero", "liquid_soft_coupled+zero"):
            q = CANDIDATES[name]
            for idx in combinations(range(4), 3):
                k = "".join("LNKC"[i] for i in idx)
                a = np.array([0.45, 0.35, 0.20])
                full = np.zeros(4)
                full[list(idx)] = a
                p = q.crust("LNKC").model.build(full)
                z = q.crust(k).model.build(a)
                assert_allclose(p.bulk(775.0), z.bulk(775.0), atol=2.0e-7)
                assert_allclose(
                    p.partials(775.0)[:, idx], z.partials(775.0), atol=2.0e-7
                )
            v = q.crust("LNKC").model.build(feed(0.05))
            assert_allclose(
                v.bulk(740.0)[2],
                MAIN.crust("LNKC").model.build(feed(0.05)).bulk(740.0)[2],
                atol=1.0e-7,
            )

    def test_contrast_cancellation(self):
        for r in read("shell_range"):
            if r["code"].endswith("_pair") or (
                r["code"].endswith("_F") and not r["code"].startswith("liquid")
            ):
                self.assertLess(
                    max(abs(float(r[k])) for k in ("lo", "hi", "p_lo", "p_hi")), 1.0e-5
                )

    def test_inequality(self):
        from separate28 import Y
        from quantum28 import CANDIDATES

        for suf, mul, n in [("", 0.1, 32), ("_expanded", 0.08, 44)]:
            for t in (651.75, 659.15, 661.55):
                a = rows("inequality" + suf, T=str(t), gas="piecewise", n="2")[0]
                b = rows("witness" + suf, T=str(t))
                self.assertEqual(len(b), n)
                u = infer(P + W)[2]
                self.assertAlmostEqual(
                    max(float(e["upper"]) for e in b), float(a["bound"])
                )
                self.assertLess(float(a["bound"]), -50.0)
                self.assertGreater(float(a["P_necessary"]), P + W)
                for r in b:
                    self.assertAlmostEqual(
                        float(r["d"]) - mul * (float(r["mu"]) - u), float(r["penalty"])
                    )
                if suf:
                    continue
                for k in [
                    "trace",
                    "liquid_soft_zero",
                    "liquid_soft_open",
                    "liquid_bare_coupled+zero",
                ]:
                    c = CANDIDATES[k].crust("LNKC")
                    row = next(r for r in b if r["model"] == k)
                    ref = plane(c, t)[0]
                    x = feed(U)

                    def f(h):
                        y = x + np.eye(4)[-1] * h
                        return (1 + h) * c.model.build(y / (1 + h)).bulk(T)[0]

                    assert_allclose(diff(f, 0.0, 0.0001), float(row["mu"]), atol=1.0e-5)
                    d = Y @ (
                        np.array([fusion(i, t)[0] for i in c.model.ids])
                        + R * t * np.log(Y)
                        + c.model.build(Y).partials(t)[0]
                        - ref
                    )
                    self.assertAlmostEqual(d, float(row["d"]), places=6)


class Networks(unittest.TestCase):
    def test_gate(self):
        from symbolic28 import gate
        from scipy.stats import binom

        x = np.linspace(0, 1, 101)
        for j in range(1, 5):
            p, d, h = gate(j)
            assert_allclose(p(x), binom.sf(j - 1, 4, x), atol=1.0e-10)
            self.assertGreater(d(x).min(), -1.0e-8)

    def test_network_chain_rule(self):
        from symbolic28 import NETS

        x = feed(np.array([0.043, 0.20]))
        t = 850.0
        for name in ("mix2_1", "switch3_1", "plus1_3", "switch4_3"):
            q = NETS[name]
            m = q.crust("LNKC").model
            v = m.build(x, True)
            h = np.einsum("i,ijkl->jkl", fields(m, t)[0], v.hess) + v.chain.calc(t)[2]
            for u in np.eye(4)[:-1] - np.eye(4)[-1]:
                assert_allclose(
                    diff(lambda z: m.build(x + z * u).bulk(t)[0], 0.0, 0.0001),
                    v.partials(t)[0] @ u,
                    atol=0.0001,
                )
                assert_allclose(
                    diff(lambda z: m.build(x + z * u).partials(t)[0], 0.0, 0.0001),
                    (np.eye(4) - x[:, None, :]) @ h @ u,
                    atol=0.005,
                )
            for idx in combinations(range(4), 3):
                a = np.array([0.45, 0.35, 0.2])
                y = np.zeros(4)
                y[list(idx)] = a
                s = "".join("LNKC"[i] for i in idx)
                assert_allclose(
                    m.build(y).partials(t)[:, idx],
                    q.crust(s).model.build(a).partials(t),
                    atol=1.0e-5,
                )

    def test_network_counts(self):
        r = read("network")
        self.assertEqual(len(r), 21)
        self.assertTrue(all(int(b["count"]) == 10 for b in r))
        self.assertEqual(sum(b["status"] == "ok" for b in r), len(read("network_grid")))
        self.assertLess(
            float(rows("pointwise_expanded", T="659.15")[0]["all_cases"]), -143.0
        )
        self.assertLess(
            max(
                float(b["onset"])
                for b in r
                if float(b["kmin"]) > 0 and b["status"] == "ok"
            ),
            641.0,
        )


if __name__ == "__main__":
    unittest.main()

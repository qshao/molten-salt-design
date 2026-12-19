"""Thermodynamic invariants, source and holdout checks."""

from unittest import TestCase
import numpy as np
from numpy.testing import assert_allclose
from scipy.special import expit
from ladder35 import R, read, state, PHASES, composition, ANIONS, balance
from solids36 import (
    solid_max,
    entropy,
    raw,
    standard,
    point,
    phase,
    FIXED,
    sp_terms,
)
from liquid36 import Law, evaluate, pair_balance, shell
from validation36 import weighted_slope
from bounds36 import bounds
from search36 import data, masks, choose, SCOPES, ALL, leaf
from conflict36 import delta, inverse_pair, row


class Physics(TestCase):
    def test_inverse(self):
        x = np.array([0.65, 0.35])
        t = 938.2
        for d in [1, 2, 4, 6]:
            for u in [0.15, 0.35, 0.5, 0.65, 0.85]:
                for t in [900.0, 1000.0, 1200.0]:
                    y = np.array([u, 1 - u])
                    v = evaluate("LC", "F", y, t, Law(FIXED, d))
                    mid = evaluate("LC", "F", [0.5, 0.5], t, Law(FIXED, d))
                    for i in [0, 1]:
                        aa = y[i] ** 2 * np.exp(
                            2 * (v[0][i] / (R * t) - np.log(y[i])) / d
                        )
                        bb = y[i] - aa
                        ker = bb / np.sqrt(aa * (1 - y[i] - bb))
                        self.assertAlmostEqual(
                            -0.5 * d * np.log((1 + ker) / 2), mid[1] / (R * t)
                        )
        for d in [1, 2, 6, 0]:
            self.assertLess(inverse_pair(0, x[0], 938.2, d, "table"), 0)
            self.assertGreater(inverse_pair(1, 0.85, 940.7, d, "table"), 0)

    def test_pairs(self):
        for q in PHASES[:12]:
            x = composition(q)
            for k in np.logspace(-3, 3, 13):
                K = np.array([[1, k], [k, 1]])
                b, p = pair_balance(x, K)
                B, P = balance(x, K)
                assert_allclose(b, B, rtol=1e-9)
                assert_allclose(p, P, atol=3e-12)
                assert_allclose(p.sum(0), x, atol=1e-12)
                self.assertTrue(np.all((b - x) * (k - 1) <= 1.0e-13))

    def test_previous(self):
        for q in PHASES[:20]:
            x = composition(q)
            s, a = q["system"], q["anion"]
            for t in [650.0, 990.0, 1300.0]:
                mu, g, h, p, c = state(s, a, x, t, FIXED)
                v = evaluate(s, a, x, t, Law())
                for k, value in zip([0, 1, 2, 4, 5], [mu, g, h, p, c]):
                    assert_allclose(v[k], value, rtol=1e-9, atol=3e-7)

    def test_pure(self):
        for a in ANIONS:
            for s in "LNKC":
                self.assertLess(abs(raw(s, a, standard(s, a)[0, 0])[0]), 1.2)
                for d in [0, 1, 2, 6]:
                    mu, g, h, c, *_ = evaluate(s, a, [1], 1040.0, Law(FIXED, d))
                    assert_allclose([mu[0], g, h, c], 0.0, atol=1e-9)
        for d in [0, 1, 2, 4, 6]:
            q = evaluate("LK", "Cl", [0.3, 0.7], 935.0, Law(FIXED, d))
            r = evaluate("LCK", "Cl", [0.3 - 1e-9, 1e-9, 0.7], 935.0, Law(FIXED, d))
            assert_allclose(q[0], r[0][[0, 2]], atol=0.001)
            assert_allclose(q[1:4], r[1:4], atol=0.001)

    def test_responses(self):
        for s, a, x in [
            ("LC", "F", np.array([0.58, 0.42])),
            ("LNKC", "Cl", np.array([0.4, 0.1, 0.2, 0.3])),
        ]:
            for law in [
                Law(),
                Law(FIXED, 0),
                Law(FIXED, 2),
                Law(FIXED, 4, "energy"),
                Law(FIXED, 2, "full"),
                Law(("direct", "screen"), 2),
            ]:
                t = 999.0
                mu, g, h, c, p, closed, conf, cv = evaluate(s, a, x, t, law)
                up = evaluate(s, a, x, t + 0.01, law)
                dn = evaluate(s, a, x, t - 0.01, law)
                assert_allclose(g - t * (up[1] - dn[1]) / 0.02, h, atol=2e-4)
                assert_allclose((up[2] - dn[2]) / 0.02, c, atol=1e-6)
                assert_allclose(p.sum(axis=1), x, atol=1e-11)
                assert_allclose(mu @ x, g + R * t * x @ np.log(x), atol=1e-7)
                basis = np.linalg.qr(np.sqrt(x)[:, None], mode="complete")[0][
                    :, 1:
                ] * np.sqrt(x[:, None])
                eps = 1e-5
                dm = np.column_stack(
                    [
                        (law(s, a, x + eps * b, t) - law(s, a, x - eps * b, t))
                        / (2 * eps)
                        for b in basis.T
                    ]
                )
                assert_allclose(x @ dm, 0.0, atol=1e-4)
                H = basis.T @ dm / (R * t)
                assert_allclose(H, H.T, atol=1e-7)
                self.assertAlmostEqual(np.linalg.eigvalsh(H)[0], cv, places=6)

    def test_competitors(self):
        for A, B in [(5957, 6044), (9800, -5200), (14500, 3278), (0.0, 0.0)]:
            for t in [300.0, 500.0, 860.0, 1000.0]:
                for offset in [-8000.0, -200.0, 0.0, 500.0, 10000.0]:
                    f, y = solid_max(0.0, offset, t, A, B)
                    z = np.linspace(0, 1, 15001)
                    e = z * offset - R * t * entropy(z) - z * (1 - z) * (A + B * z)
                    self.assertGreaterEqual(f + 1e-7, e.max())
                    self.assertAlmostEqual(
                        f,
                        y * offset - R * t * entropy(y) - y * (1 - y) * (A + B * y),
                        places=7,
                    )
        for q in PHASES[:20]:
            s, a = q["system"], q["anion"]
            x = composition(q)
            t, who, y = point(s, a, x)
            d = phase(s, a, t, Law()(s, a, x, t))
            self.assertLess(abs(d[0]), 1e-4)
            self.assertGreaterEqual(t + 1.0e-5, point(s, a, x, mode="pure")[0])

    def test_thermal_bounds(self):
        for x in [0.1, 0.2, 0.5, 0.75]:
            for d in [1, 2, 4, 6]:
                for energy in [-1.0e3, -5.0e3, -2.0e4, -6.0e4]:

                    def p(t):
                        k = np.exp(-energy / (R * t))
                        return (
                            2
                            * pair_balance(
                                np.array([x, 1 - x]), np.array([[1, k], [k, 1]])
                            )[1][0, 1]
                        )

                    h = d * energy * p(1024.15) / 2
                    v = bounds(x, 935.2, h, d)
                    ts = np.linspace(935.2, 1182.0, 15)
                    hs = np.array([d * energy * p(t) / 2 for t in ts])
                    self.assertLessEqual(
                        (np.diff(hs) / np.diff(ts)).max(), min(v) + 1e-6
                    )
                    w = 1 + np.arange(1, len(ts) + 1, dtype=float) ** 1.5
                    dy = weighted_slope(ts, hs, w)
                    self.assertLessEqual(dy, min(v) + 1e-6)
                    if x == 0.5:
                        self.assertAlmostEqual(
                            h, d * energy * expit(-energy / (R * 1024.15)) / 2
                        )

    def test_sign(self):
        for kind in ("table", "janaf", "delta"):
            q = row(kind, 0.01, 0.0, 2.5, 3.0, 10000.0, 100.0)
            self.assertGreater(q[12], 147000.0)
            self.assertLess(q[14], 44000.0)
            for t in np.linspace(935.7, 943.2, 99):
                for j, x in [(0, 0.64), (1, 0.86)]:
                    self.assertGreater(
                        delta(j, x, t + 0.01, kind), delta(j, x, t, kind)
                    )
            for d in [1, 2, 4, 6]:
                for x in [0.53, 0.65, 0.85]:
                    for k in np.logspace(-3, 3, 15):
                        b, _ = pair_balance(
                            np.array([x, 1 - x]), np.array([[1, k], [k, 1]])
                        )
                        v = d * np.log(b[0] / x)
                        mid = -d * 0.5 * np.log((1 + k) / 2)
                        self.assertGreaterEqual(mid * v, -1e-12)
                        self.assertLessEqual(abs(v), abs(mid) + 1e-9)

    def test_holdouts(self):
        A = data(ALL)
        ids = [ALL.index(law) for law in SCOPES["tree"]]
        for split, block in [("anion", "Cl"), ("pair", "LK"), ("pair", "NC")]:
            mask = masks(A, split, block)
            i = choose(A, mask, ids)
            B = [v.copy() for v in A]
            for v, m in zip(B, mask):
                v[:, ~m] = np.nan
            self.assertEqual(i, choose(B, mask, ids))
            if block == "LK":
                self.assertFalse(mask[1].any() or mask[2].any())
        for k, q in enumerate(PHASES[:12]):
            s, a = q["system"], q["anion"]
            for law in SCOPES["tree"]:
                assert_allclose(
                    shell(s, a, 870.0, law)[0], shell(s, a, 870.0, leaf(s, a, law))[0]
                )

    def test_inputs(self):
        self.assertEqual(len(read("chloride_symbols", "inputs")), 104)
        self.assertEqual(len(read("fluoride_phase", "inputs")), 95)
        self.assertEqual(len(read("observations", "inputs")), 25)
        for q in PHASES[:12]:
            s, a = q["system"], q["anion"]
            x = composition(q)
            v = sp_terms(s, a, x, 988.0)
            self.assertAlmostEqual(x @ v[0] - R * 988.0 * x @ np.log(x), v[1])
        for q in read("search"):
            if (q["scenario"], q["scope"], q["goal"]) == ("old", "tree1", "joint"):
                assert_allclose(
                    [
                        float(q[k])
                        for k in ("pair_rms", "pair_max", "anion_rms", "anion_max")
                    ],
                    [54.970327, 113.983831, 61.730737, 123.289889],
                    atol=1e-5,
                )


class SolidSensitivity(TestCase):
    def test_ratio(self):
        for d in (1, 2, 8, 20):
            for e in (0.05, 0.3, 0.7):
                for w in (0.3, 0.72, 0.82):

                    def neg(u):
                        k = 2 * np.exp(2 * u / d) - 1
                        x = np.array([(1 + w) / 2, (1 - w) / 2])
                        b, m = pair_balance(x, np.array([[1, k], [k, 1]]))
                        return -d * np.log(b / x)

                    a = 1 / (2 * np.exp(2 * e / d) - 1)
                    r = np.hypot(w, a * np.sqrt(1 - w * w))
                    exact = (
                        (1 + a)
                        / (1 + r)
                        * np.array([(1 - w) * (1 - w / r), (1 + w) * (1 + w / r)])
                    )
                    assert_allclose(
                        exact, (neg(e + 1.0e-5) - neg(e - 1.0e-5)) / 2.0e-5, atol=5.0e-9
                    )
                    self.assertLessEqual(exact[0], (1 - w) ** 2 + 1.0e-12)

    def test_degree_bound(self):
        from solution36 import possible, KINDS, saturated

        for kind in KINDS:
            z = possible(kind, 0.01, n=64)
            self.assertGreater(z[7], 0.05)
            self.assertLess(z[8], 8000.0)
            self.assertLess(z[-1], 0.0)
            self.assertLessEqual(z[8], possible(kind, 0.01, n=16)[8])
        for host in "LC":
            x = np.array([0.15, 0.85])
            self.assertAlmostEqual(
                saturated("LC", x, "35", host, 0.0, 1.0)[0],
                saturated("LC", x, "35", "L", 0.0, 1.0)[0],
            )
            self.assertAlmostEqual(
                saturated("LC", x, "35", host, 10448.0, 0.085)[0],
                saturated("LC", x, "35", host, 10448.0, 0.085, "table")[0],
            )


class CageLaws(TestCase):
    def test_curvature_and_envelope(self):
        from cage36 import Cage, run, tangent

        for s, a, x in [
            ("LNKC", "Cl", [0.31, 0.04, 0.25, 0.4]),
            ("LC", "F", [0.38, 0.62]),
            ("KCN", "F", [0.76, 0.1, 0.14]),
        ]:
            x = np.array(x)
            t = 938.0
            for d in (0, 2, 6, 12):
                for sep in ("outside", "together"):
                    for strain in ("global", "local", "axis"):
                        law = Cage(d, strain, "mutual", sep, 3)
                        v = run(s, a, x, t, law)
                        D = tangent(x)
                        eps = 1.0e-5
                        G = (
                            np.array(
                                [
                                    (
                                        law(s, a, x + eps * y, t)
                                        - law(s, a, x - eps * y, t)
                                    )
                                    / (2 * eps)
                                    for y in D.T
                                ]
                            )
                            @ D
                            / (R * t)
                        )
                        assert_allclose(G, G.T, atol=1.0e-8)
                        assert_allclose(v[7], np.linalg.eigvalsh(G)[0], atol=1.0e-7)
                        assert_allclose(
                            x @ v[0], v[1] + R * t * x @ np.log(x), atol=1.0e-8
                        )
                        assert_allclose(v[4].sum(axis=1), x, atol=1.0e-10)
                        assert_allclose(v[0], law(s, a, x, t))
                        for y in D.T:
                            dw = (
                                run(s, a, x + eps * y, t, law)[1]
                                - run(s, a, x - eps * y, t, law)[1]
                            ) / (2 * eps)
                            assert_allclose(
                                y @ (v[0] - R * t * np.log(x)), dw, atol=3.0e-4
                            )
                        left, right = [
                            run(s, a, x, t + dt, law) for dt in (-0.01, 0.01)
                        ]
                        assert_allclose(
                            v[1] - t * (right[1] - left[1]) / 0.02, v[2], atol=2.0e-5
                        )
                        assert_allclose((right[2] - left[2]) / 0.02, v[3], atol=1.0e-6)
                        self.assertGreaterEqual(v[3], -1.0e-10)

    def test_endpoints(self):
        from cage36 import Cage, run

        for law in (
            Cage(),
            Cage(0, "axis"),
            Cage(6, "global", "mutual", "together", 1),
        ):
            for a in ("F", "Cl"):
                for s in "LNKC":
                    v = run(s, a, [1.0], 950.0, law)
                    assert_allclose(v[1:4], 0.0, atol=1.0e-9)
                    assert_allclose(v[0], 0.0, atol=1.0e-9)
                v = run("LC", a, [0.3, 0.7], 909.0, law)
                w = run("CL", a, [0.7, 0.3], 909.0, law)
                y = run("LKC", a, [0.3, 1.0e-9, 0.7 - 1.0e-9], 909.0, law)
                assert_allclose(v[0], w[0][::-1], atol=1.0e-8)
                assert_allclose(v[0], y[0][[0, 2]], atol=1.0e-3)
                assert_allclose(v[1:4], y[1:4], atol=1.0e-3)


class Excitations(TestCase):
    def test_electronic(self):
        from orientation36 import Shell, response
        from cage36 import tangent

        s = "LNKC"
        a = "Cl"
        x = np.array([0.12, 0.28, 0.19, 0.41])
        t = 978.0
        D = tangent(x)
        for n in (1, 2, 3, 6):
            for law in (Shell("field", n, 1), Shell("strain", n, 5, 2, "axis")):
                r = law.state(s, a, x, t)
                left, right = [law.state(s, a, x, t + u) for u in (-0.01, 0.01)]
                assert_allclose(
                    r[1] - t * (right[1] - left[1]) / 0.02, r[2], atol=1.0e-5
                )
                assert_allclose((right[2] - left[2]) / 0.02, r[3], atol=1.0e-6)
                assert_allclose(r[0], law(s, a, x, t))
                G = (
                    np.array(
                        [
                            (
                                law(s, a, x + 1.0e-6 * y, t)
                                - law(s, a, x - 1.0e-6 * y, t)
                            )
                            / 2.0e-6
                            for y in D.T
                        ]
                    )
                    @ D
                    / (R * t)
                )
                assert_allclose(G, G.T, atol=1.0e-8)
                assert_allclose(r[7], np.linalg.eigvalsh(G)[0], atol=1.0e-8)
                c = response(s, a, t, law)
                self.assertTrue((c[0] <= 1.0e-9).all())
                self.assertTrue((c[1] <= 1.0e-9).all())
                self.assertTrue((c[2] >= 0.0).all())
                for i in s:
                    assert_allclose(law.state(i, a, [1.0], t)[1:4], 0.0, atol=1.0e-8)


class FeatureChoice(TestCase):
    def test_invariance(self):
        from gates36 import Gate, partition, POLICY

        for name in POLICY:
            for a in ("F", "Cl"):
                law = Gate(name)
                M = partition("LNKC", a, law)
                for i in range(4):
                    for j in range(i):
                        v = partition("LNKC"[i] + "LNKC"[j], a, law)
                        assert_allclose(
                            [q[i, j] for q in M], [q[0, 1] for q in v], atol=1.0e-9
                        )
                x = np.array([0.37, 0.08, 0.25, 0.30])
                q = law.state("LNKC", a, x, 955.0)
                p = law.state("CKNL", a, x[::-1], 955.0)
                assert_allclose(q[0], p[0][::-1], atol=1.0e-8)
                assert_allclose(q[1:4], p[1:4], atol=1.0e-8)
                assert_allclose(q[7], p[7], atol=1.0e-10)

    def test_leave_out(self):
        from experiment36 import (
            TAG,
            HALIDE,
            SYSTEM,
            BIN,
            splits,
            PRIMARY,
            system_weight,
            SAMPLES,
        )

        self.assertEqual(len(SAMPLES), 432)
        for tag in ("anchor", "curve"):
            mask = TAG == tag
            w = system_weight(mask)
            for s in set(SYSTEM[mask]):
                for a in ("F", "Cl"):
                    self.assertAlmostEqual(
                        w[(HALIDE[mask] == a) & (SYSTEM[mask] == s)].sum(), 1 / 12
                    )
        for split, block, held in splits():
            if split == "full":
                continue
            for plan, terms, weight, scaling, allowed in PRIMARY:
                active = allowed & ~held
                self.assertFalse((active & ~BIN).any())
                if split == "pair":
                    self.assertNotIn(block, SYSTEM[active])
                if split == "cation":
                    self.assertFalse(any(block in s for s in SYSTEM[active]))
                if split == "anion":
                    self.assertNotIn(block, HALIDE[active])


class ShapeBounds(TestCase):
    def test_competitors(self):
        from solid_shape36 import W, bounds, saturation_bound, mu_rt
        from scipy.optimize import brentq

        lo, hi = 0.248, 0.3328
        mincurv = bounds(lo, hi, False)[0]
        self.assertGreater(mincurv, 38000.0)
        self.assertLess(saturation_bound(0.2528, 0.0048), 791.41)
        for u in np.linspace(0.248, 0.2576, 13):

            def sol(t):
                return np.logaddexp(*mu_rt(W, u, t))

            y = brentq(sol, 730.0, 960.0)
            self.assertLess(y, 791.41)
        for u in np.linspace(lo, hi, 8):
            for t in [730.0, 810.0, 950.0]:
                r = W.state("LC", "Cl", [u, 1 - u], t)
                self.assertGreater(r[7] * R * t / (u * (1 - u)), mincurv)

                def ddx(x):
                    return mu_rt(W, x, t) * R * t @ np.array([1 / 3, 2 / 3])

                numeric = (ddx(u + 1.0e-5) - ddx(u - 1.0e-5)) / 2.0e-5
                self.assertGreater(numeric, 0.0)
                self.assertAlmostEqual(
                    numeric, (1 / 3 - u) * r[7] * R * t / (u * (1 - u)), delta=5.0e-4
                )


class Smooth(TestCase):
    def test_gibbs(self):
        from smooth36 import Blend, store
        from cage36 import tangent
        from sensitivity36 import W
        from experiment36 import SAMPLES

        for q in SAMPLES[:20]:
            s, a = q.s, q.a
            t = q.t
            x = np.array(q.x)
            hard = Blend(0, 0, "axis", "bare", "fusion", "same", "off")
            assert_allclose(hard(s, a, x, t), W(s, a, x, t), atol=1.0e-8)
            for law in (
                Blend(),
                Blend(6, 36, "shared", "mutual", "elastic", "work", "mobile"),
            ):
                args, sc = store(s, a, law)
                assert_allclose(args[0][0] / 6 + args[1][0] + args[2][0], 1.0)
                v = law.state(s, a, x, t)
                before, after = [law.state(s, a, x, t + dt) for dt in (-0.01, 0.01)]
                assert_allclose(
                    v[1] - t * (after[1] - before[1]) / 0.02, v[2], atol=0.0001
                )
                assert_allclose((after[2] - before[2]) / 0.02, v[3], atol=1.0e-6)
                assert_allclose(v[0], law(s, a, x, t))
                D = tangent(x)
                G = (
                    np.array(
                        [
                            (
                                law(s, a, x + 1.0e-6 * y, t)
                                - law(s, a, x - 1.0e-6 * y, t)
                            )
                            / 2.0e-6
                            for y in D.T
                        ]
                    )
                    @ D
                    / (R * t)
                )
                assert_allclose(G, G.T, atol=1.0e-8)
                assert_allclose(v[7], np.linalg.eigvalsh(G)[0], atol=1.0e-7)
                assert_allclose(v[1], x @ v[0] - R * t * x @ np.log(x), atol=1.0e-8)
                for salt in s:
                    assert_allclose(law.state(salt, a, [1.0], t)[1:4], 0.0, atol=1.0e-9)


class Finalists(TestCase):
    def test_stoichiometry_and_mass_action(self):
        from association36 import LIB, shift, species

        for s, a, x in [
            ("LNKRC", "Cl", [0.11, 0.12, 0.21, 0.22, 0.34]),
            ("LKR", "F", [0.44, 0.12, 0.44]),
        ]:
            x = np.array(x)
            for law in LIB:
                n, h, p = species(law, s, a)
                mu, y, z, hm, cp, H = shift(law, s, a, x, 900, True)
                d = len(s)
                assert_allclose(y.sum(), 1, atol=1.0e-10)
                assert_allclose(z * (y[:d] + n.T @ y[d:]), x, atol=2.0e-10)
                assert_allclose(
                    np.log(y[d:]), p - h / (R * 900) + n @ np.log(y[:d]), atol=1.0e-8
                )
                self.assertGreaterEqual(cp, 0.0)

    def test_species_heat_and_cp(self):
        from association36 import Cluster, shift

        for s, a, x in [
            ("LNKC", "F", [0.43, 0.16, 0.31, 0.1]),
            ("NKR", "Cl", [0.2, 0.53, 0.27]),
        ]:
            x = np.array(x)
            for law in (Cluster("one", "net", 1), Cluster("preferred", "share", 6)):

                def f(t):
                    mu, y, z, h, cp, H = shift(law, s, a, x, t, True)
                    return np.array([x @ mu / t, h, cp])

                t = 890.0
                v = f(t)
                d = (f(t + 0.02) - f(t - 0.02)) / 0.04
                assert_allclose([-t * t * d[0], d[1]], v[1:], rtol=1e-6, atol=2e-6)

    def test_directional_derivatives(self):
        from volume36 import shift
        from enclose36 import V1, V12
        from fourth36 import delta
        from neighbor36 import change, Neighbor
        from association36 import Cluster, shift as pack
        from cage36 import tangent
        from compatible36 import potential
        from fullbound36 import C1, C3

        for s, a, x in [
            ("LNKRC", "Cl", [0.06, 0.47, 0.15, 0.14, 0.18]),
            ("RLKC", "F", [0.23, 0.41, 0.27, 0.09]),
        ]:
            x = np.array(x)
            D = tangent(x)

            def terms(v):
                for m in [V1, V12]:
                    yield shift(m, s, a, v)
                for n in (0, 1, 4, 6):
                    yield delta(s, a, v, n, "field")
                for m in [C1, C3]:
                    yield potential(m, s, a, v, True)
                yield change(Neighbor("C1", "joint", "spring", 1), s, a, v)
                mu, _, _, _, _, H = pack(
                    Cluster("short", "share", 6), s, a, v, 900.0, True
                )
                yield mu, mu @ v, R * 900 * H

            for v in D.T:
                b = 1.0e-5
                for (mu, g, H), (p, gp, _), (m, gm, _) in zip(
                    terms(x), terms(x + b * v), terms(x - b * v)
                ):
                    assert_allclose(x @ mu, g, atol=2.0e-8)
                    assert_allclose(
                        v @ mu, (gp - gm) / (2 * b), rtol=2.0e-6, atol=5.0e-7
                    )
                    assert_allclose(
                        D.T @ H @ v, D.T @ (p - m) / (2 * b), rtol=2.0e-6, atol=1.0e-6
                    )
                    assert_allclose(x @ (p - m) / (2 * b), 0.0, atol=2.0e-5)

    def test_fusion_replay(self):
        from predict36 import CATIONS, result

        for r in read("ten_pure"):
            q = result({CATIONS[r["s"]] + r["a"]: 1.0})
            assert_allclose(q["liquidus_K"], float(r["T"]), atol=1.0e-6)
            assert_allclose(
                [q[key] for key in ("G_mix_J_mol", "H_mix_J_mol", "Cp_ex_J_mol_K")],
                0,
                atol=1.0e-9,
            )

    def test_invalid_requests(self):
        from predict36 import result

        for v in [
            {},
            {"LiF": 0.9},
            {"LiF": 0.4, "NaCl": 0.6},
            {"LiF": -0.1, "KF": 1.1},
            {"XF": 1.0},
            {"KF": np.nan},
        ]:
            with self.assertRaises(ValueError):
                result(v)
        with self.assertRaises(ValueError):
            result({"KF": 1}, 444.0)

    def test_full_thermodynamics(self):
        from predict36 import result
        from audit36 import DATA
        from predict36 import CATIONS

        for i in (19, 520, 524):
            q = DATA[i]
            salts = {CATIONS[k] + q.a: v for k, v in zip(q.s, q.x)}
            for code in ["C1", "V1", "V12", "JV12", "JV1"]:
                t = 900.0

                def measure(v):
                    r = result(salts, v, code)
                    return np.array(
                        [r["G_mix_J_mol"] / v, r["H_mix_J_mol"], r["Cp_ex_J_mol_K"]]
                    )

                d = (measure(t + 0.02) - measure(t - 0.02)) / 0.04
                assert_allclose(
                    measure(t)[1:], [-d[0] * t * t, d[1]], rtol=1.0e-6, atol=1.0e-6
                )
                model = result(salts, t, code)
                line = next(
                    r
                    for r in read("combo_points")
                    if r["id"] == str(i) and r["law"] == code
                )
                assert_allclose(model["liquidus_K"], float(line["T"]), atol=1.0e-6)
                self.assertEqual(model["first_solids"], [line["solid"]])
                self.assertGreater(
                    min(model["tangent_curvatures_relative_to_ideal"]), 0.10
                )

    def test_permutation(self):
        from predict36 import result
        from enclose36 import V12
        from coexist36 import available
        from itertools import permutations

        b = "LNKRC"
        x0 = np.array([0.34, 0.18, 0.23, 0.09, 0.16])
        for a in ANIONS:
            m = V12(b, a, x0, 925.0)
            ref, Y = available(b, a, m, 925.0)
            for p in permutations(range(len(b))):
                s = "".join(b[k] for k in p)
                x = x0[list(p)]
                mu = V12(s, a, x, 925.0)
                assert_allclose(mu, m[list(p)], atol=2.0e-8)
                v, y = available(s, a, mu, 925.0)
                assert_allclose([v[k] for k in ref], list(ref.values()), atol=1.0e-6)
                for k in Y:
                    assert_allclose(y[k], Y[k][list(p)], atol=1.0e-7)
        self.assertEqual(result({"LiF": 0.0, "KF": 1.0}), result({"KF": 1.0}))

    def test_faces(self):
        from enclose36 import V1, V12
        from volume36 import shift
        from audit36 import LAWS

        for a in ANIONS:
            for s in ["LN", "LC", "KR", "NR", "RC"]:
                for f in [V1, V12]:
                    x = np.array([0.66, 0.34])
                    assert_allclose(f(s, a, x, 860.0), LAWS["C1"](s, a, x, 860.0))
                    q = np.r_[x * (1.0 - 1e-12), 1.0e-12]
                    extra = next(k for k in "LNKRC" if k not in s)
                    u = shift(f, s + extra, a, q)
                    assert_allclose(u[0][:2], 0.0, atol=1.0e-9)
                    assert_allclose(u[1], 0.0, atol=1.0e-9)

    def test_coexistence_support(self):
        from coexist36 import available
        from events36 import solids

        s = "LNKC"
        mu = np.array([-4.0, -2.0, -6.0, -9.0]) * 1.0e3
        for a in ANIONS:
            v, Y = available(s, a, mu, 733.0)
            sol = solids(s, a, mu, 733.0)
            for k in sol:
                assert_allclose(sol[k][1], Y[k])
                for i in range(len(s)):
                    from rubidium36 import drives

                    def f(b):
                        return drives(s, a, mu + b * np.eye(4)[i], 733.0)[k]

                    assert_allclose((f(0.01) - f(-0.01)) / 0.02, Y[k][i], atol=2.0e-6)

    def test_invariants(self):
        for q in read("coexist"):
            if q["status"] != "ok":
                continue
            x = np.array(q["x"].split("/"), float)
            A = np.array([u.split("/") for u in q["solids"].split("|")], float)
            lever = np.array(q["amounts"].split("/"), float)
            assert_allclose(A.T @ lever, x, atol=1.0e-7)
            self.assertLess(float(q["other"]), 1.0e-4)
            self.assertAlmostEqual(
                float(q["T"]) - float(q["Tref"]), float(q["error"]), places=7
            )
        self.assertTrue(all(float(q["margin"]) > 0 for q in read("coexist_bound")))

    def test_alternate_hypotheses(self):
        from fourth36 import INDEX

        self.assertEqual(len(INDEX), 3)
        for q in read("fourth"):
            self.assertEqual(int(q["upper_pass"]), int(float(q["peak4"]) < 10))
            self.assertAlmostEqual(float(q["S6_error"]) + 4, float(q["S6_cool"]))
        self.assertFalse(any(int(r["joint"]) for r in read("fourth")))
        for q in read("fourth_face") + read("arrest_witness"):
            self.assertGreater(min(float(q["wet_min"]), float(q["dry_min"])), 0.0)
            self.assertLess(float(q["surplus"]), 1.0e-5)
            self.assertAlmostEqual(float(q["trial_change"]), float(q["gap"]) * 0.01)

    def test_duality(self):
        replay = read("dual_replay")
        self.assertEqual(len(replay), 98)
        self.assertLess(max(float(q["error"]) for q in replay), 1.0e-4)
        self.assertGreater(min(float(q["gap"]) for q in replay), 0.0)
        q = next(
            q
            for q in replay
            if all(
                q[k] == v
                for k, v in dict(
                    law="C1", id="524", degree="5", alpha="0.0", extra="10.0"
                ).items()
            )
        )
        self.assertGreater(float(q["gap"]), 887.0)

    def test_bound(self):
        for q in read("budget_strength"):
            if (
                q["law"] == "C1"
                and float(q["step"]) == 0
                and float(q["extra"]) == 10
                and q["regular"] == "1"
            ):
                self.assertGreater(float(q["Kinf"]), 1035.0)
                self.assertLess(float(q["tail"]), 1.0e-20)
                assert_allclose(
                    float(q["minus_dG_kJ"]),
                    R * 904.15 * np.log(float(q["Kinf"])) * 0.001,
                )
                return
        self.fail("Missing regular-solution necessary bound")

    def test_certs(self):
        for name, n in [("volume_certificate", 24), ("combo_certificate", 72)]:
            rows = read(name)
            self.assertEqual(len(rows), n)
            for k in set((q["law"], q["a"]) for q in rows):
                t = 450.0
                for q in rows:
                    if (q["law"], q["a"]) != k:
                        continue
                    self.assertEqual(float(q["Tlo"]), t)
                    self.assertEqual(int(q["success"]), 1)
                    self.assertGreaterEqual(float(q["fraction"]), 0.1)
                    t = float(q["Thi"])
                self.assertEqual(t, 1500)
        self.assertTrue(all(q["pass"] == "True" for q in read("neighbor_certificate")))
        vals = read("final_caution")
        self.assertLess(min(float(q["curvature"]) for q in vals), 0)
        assert_allclose(
            [float(q["curvature"]) for q in vals],
            [float(q["eigenvalue"]) for q in vals],
            atol=0.0001,
        )

    def test_cert_input(self):
        from enclose36 import serialize, V12

        q = np.array(serialize(V12, "F", 500.0, 600.0, 0.1).split(), float)
        self.assertEqual(len(q), 7 + 10 + 4 * 25 + 125)
        assert_allclose(q[92:117], 0.0)
        w = q[117:].reshape(5, 5, 5)
        assert_allclose(w, w.transpose(2, 0, 1))
        self.assertEqual(np.count_nonzero(w), 60)

    def test_roots(self):
        for name in ("cluster_scans", "volume_scans", "combo_points"):
            for q in read(name):
                self.assertEqual(int(q["roots"]), 1)
                self.assertGreater(float(q.get("slope", q.get("entropy"))), 0.0)

    def test_strict_and_width(self):
        from ten36 import stats, VALID
        from audit36 import WIDTH

        e = np.full(len(VALID), 10.0)
        z = stats(e, VALID)
        self.assertEqual(z[13], 0)
        self.assertEqual(z[14], 391)
        self.assertEqual(z[15], np.sum(np.isfinite(WIDTH[VALID])))
        checks = read("ten_identical")
        self.assertAlmostEqual(max(float(q["min_peak"]) for q in checks), 15.55)
        self.assertAlmostEqual(float(checks[0]["min_distance"]), 12.8)

    def test_holdouts(self):
        from audit36 import DATA
        from ten36 import VALID

        for name in ["final_folds", "combo_folds"]:
            for q in read(name):
                i = int(q["id"])
                self.assertTrue(VALID[i])
                k = q["held"]
                r = DATA[i]
                if q["omit"] == "system":
                    self.assertEqual(k, r.s + r.a)
                if q["omit"] == "cation":
                    self.assertIn(k, r.s)
                if q["omit"] == "anion":
                    self.assertEqual(k, r.a)

    def test_ledger(self):
        from grade36 import metrics

        for law in ("SP", "C1", "V12", "V1", "35", "A3"):
            pts = [
                q for q in read("final_points") if q["law"] == law and int(q["primary"])
            ]
            self.assertEqual(len(set(q["id"] for q in pts)), 391)
            y = np.array([float(q["T"]) for q in pts])
            t = np.array([float(q["predicted"]) for q in pts])
            e = t - y
            self.assertEqual(sum(abs(e) < 10), sum(int(q["under10"]) for q in pts))
            r = metrics(
                e,
                np.array([q["key"] for q in pts]),
                np.array([float(q["width"]) for q in pts]),
            )
            q = next(
                q
                for q in read("grades_groups")
                if q["law"] == law and q["group"] == "core"
            )
            assert_allclose(r, [float(q[k]) for k in list(q)[2:]], atol=2.0e-5)

    def test_stress(self):
        for law in ("V12", "V1", "JV1", "JV12", "C1"):
            rows = [q for q in read("grades_trials") if q["law"] == law]
            self.assertEqual(len(rows), 512)
            self.assertTrue(all(float(q["curvature"]) > 0 for q in rows))
            self.assertTrue(all(float(q["peak"]) > 10 for q in rows))

    def test_gradient_operator(self):
        from gradient36 import examples, bound
        from volume36 import base, tangent, shift
        from enclose36 import V12

        for panel, s, x, t, y, z, d in examples():
            a, b = (x, y[0]) if d == 1 else (y[0], x)
            high = max(t, z[0]) - 10
            mag = bound(a, a, b, b)
            for f in np.arange(0.0, 1.05, 0.1):
                c = a * (1 - f) + b * f
                h = np.diag(1 / c) + base(s, "F", c, high) + shift(V12, s, "F", c)[2]
                D = tangent(c)
                v = np.linalg.eigvalsh(D.T @ h @ D)
                self.assertTrue(
                    np.all((np.eye(3) - c) @ h @ (b - a) <= v.max() * mag + 1e-10)
                )


class EnsembleTests(TestCase):
    def test_members(self):
        from hull36 import members
        from audit36 import DATA
        from rubidium36 import drives

        for i in [8, 108, 523, 524, 751, 19]:
            q = DATA[i]
            temp = {
                r["law"]: float(r["predicted"])
                for r in read("final_points")
                if int(r["id"]) == i
            }
            temp.update(
                {
                    r["law"]: float(r["T"])
                    for r in read("combo_points")
                    if int(r["id"]) == i
                }
            )
            self.assertEqual(len(temp), 18)
            for k, t in temp.items():
                v = members(q, t)[k]
                self.assertLess(abs(max(drives(q.s, q.a, v, t).values())), 1e-4)

    def test_convexity_bounds(self):
        from hull36 import members, limits
        from adaptive36 import rays
        from audit36 import DATA
        from rubidium36 import drives

        rng = np.random.default_rng(403)
        for i in (524, 751, 434, 8, 19):
            q = DATA[i]
            t = q.t + 10
            vals = np.array(list(members(q, t).values()))
            (lo, _), (hi, _) = limits(q, t, vals)
            for mix in rng.dirichlet(np.ones(len(vals)), size=7):
                test = max(drives(q.s, q.a, mix @ vals, t).values())
                self.assertTrue(lo - 1e-8 <= test <= hi + 1e-8)
            for sign in (1, -1):
                _, edge = rays(q, t, sign)
                self.assertTrue(np.all(sign * (edge[1, 1] - vals[:12]) >= -1e-5))
            self.assertTrue(np.all(np.isfinite(vals)))

    def test_composition_gate(self):
        from draw36 import LIB, adjust, states

        x = np.array([0.23, 0.19, 0.15, 0.43])
        s, a = "LNKC", "F"
        for law, val in zip(LIB, states(s, a, x), strict=True):
            for actual, expect in zip(adjust(law, s, a, x), val, strict=True):
                assert_allclose(actual, expect, atol=1.0e-12)
            mu, g, H = val
            self.assertAlmostEqual(x @ mu, g, places=12)
            u = np.array([0.31, -0.18, 0.15, -0.28])
            d = 1.0e-5
            plus = adjust(law, s, a, x + d * u)
            minus = adjust(law, s, a, x - d * u)
            self.assertAlmostEqual((plus[1] - minus[1]) / (2 * d), u @ mu, places=7)
            self.assertAlmostEqual(
                u @ (plus[0] - minus[0]) / (2 * d), u @ H @ u, places=6
            )
            self.assertAlmostEqual(x @ (plus[0] - minus[0]) / (2 * d), 0.0, places=6)
            assert_allclose(
                adjust(law, "NK", "Cl", np.array([0.53, 0.47]))[0], 0.0, atol=1e-12
            )

    def test_gate_validation(self):
        from audit36 import DATA
        from draw36 import LIB, INDEX

        rows = read("draw_points")
        self.assertEqual(len(rows), len(LIB) * len(INDEX))
        self.assertTrue(
            all(int(q["roots"]) == 1 and float(q["slope"]) > 0 for q in rows)
        )
        for q in read("draw_folds"):
            row = DATA[int(q["id"])]
            if q["omit"] == "system":
                self.assertEqual(q["held"], row.id)
            if q["omit"] == "cation":
                self.assertIn(q["held"], row.s)
            if q["omit"] == "anion":
                self.assertEqual(q["held"], row.a)

    def test_fixed_solid_witness(self):
        from hull36 import response
        from audit36 import DATA
        from dual36 import costs
        import compatible36 as c
        import neighbor36 as n
        import volume36 as v
        from scipy.special import xlogy

        libs = []
        for family, name, col in [
            (c.LIB, "selection_guards", "curvature"),
            (n.LIB, "neighbor_scores", "stable"),
            (v.LIB, "final_guard", "pass"),
        ]:
            keep = {r["law"] for r in read(name) if float(r[col]) > 0}
            libs.append([q for q in family if q.key in keep])
        q = DATA[524]
        for r in read("hull_solid")[:20]:
            t = float(r["T"])
            z = response(q, t, libs)[-1]
            self.assertEqual(len(z), 1075)
            y = np.array([0.0, float(r["yK"]), 1 - float(r["yK"])])
            solid = R * t * xlogy(y, y).sum() + float(r["omega"]) * y[1] * y[2]
            value = (z + costs(q.s, q.a, t)) @ y - solid
            self.assertAlmostEqual(float(r["min_drive"]), min(value), places=6)

    def test_readout(self):
        from readout36 import MODELS

        rows = read("readout_points")
        for law in MODELS:
            q = [r for r in rows if r["law"] == law]
            self.assertEqual(len(set(r["id"] for r in q)), 244)
            for r in q:
                self.assertLessEqual(float(r["gap"]), abs(float(r["error"])) + 1e-5)
        for r in read("readout_arrests"):
            if r["kind"] != "eutectic":
                continue
            f = float(r["max_tie_liquid"])
            b = np.array(r["feed"].split("/"), float)
            x = np.array(r["x"].split("/"), float)
            phases = np.array(
                [v.split("/") for v in r["compositions"].split("|")], float
            )
            remain = np.linalg.solve(phases.T, b - f * x)
            self.assertAlmostEqual(min(remain), 0.0, places=7)
            self.assertAlmostEqual(sum(remain) + f, 1.0, places=7)

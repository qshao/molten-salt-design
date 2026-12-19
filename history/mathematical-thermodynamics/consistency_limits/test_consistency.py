"""Independent invariants and regression checks. Run after making results."""

import unittest
from itertools import product
from dataclasses import replace
import numpy as np
from numpy.testing import assert_allclose
from base27 import R, LK, INPUTS, CENTRAL, CENTER, PARAMS, data, vector, read
from phase import NOMINAL, edge
from cages import GATES, factors, response, corrected, result, PIVOT, ANCHOR_T
from thermal_motif import term, weight
from shape_tests import binary
from predict27 import predict
from motif_check import invariant, drives
from drop_heat import RAW, PRINTED, points, slope, kernel, curvature
from caloric_bound import necessary
from finite_levels import ratio, floor
from invariant_test import deriv, junction, latent, latent_h
from transfer_laws import surface, refs, RULES
from imbalance import correction, offsets
from tangent_gaps import imposed
from reconstruction import build
from semigrand import select, same_T, energy_chords
from dilution import raw, field
import heavy_transfer as ht


def rows(file, **filters):
    return [q for q in read(file) if all(q[k] == str(v) for k, v in filters.items())]


class Evidence(unittest.TestCase):
    def test_cap_calibration(self):
        x, y, w = vector()[1121]
        f, h, b = data()[1121]
        assert_allclose(x, f, atol=0.00014)
        assert_allclose(y, h, atol=4.0)
        assert_allclose(w, b, atol=1.2)
        self.assertEqual(sum(len(v[0]) for v in vector().values()), 25)
        self.assertEqual(len(rows("figure", recovered=1)), 3)

    def test_coverage(self):
        self.assertEqual(len(read("observations")), 25)
        self.assertEqual(len(RAW), 115)
        records = read("catalog", INPUTS)
        self.assertEqual(
            [
                sum(int(r[k]) for r in records)
                for k in ["rows", "unique", "repeated", "overlapping"]
            ],
            [312, 304, 6, 2],
        )
        self.assertEqual(len(read("responses", INPUTS)), 216)

    def test_affine_intervals(self):
        from contrasts import affine

        x = np.array([0.24, 0.86, 0.33, 0.49])
        b = np.array([4.0, 0.6, 2.0, 3.0])
        z = np.array([[4.0, 10.0, 7.0, 6.0], [4.0, 10.0, 99.0, 6.0]])
        lo, hi = affine(x, z, b)
        self.assertLess(lo[0], hi[0])
        self.assertGreater(lo[1], hi[1])
        for s in (lo[0], hi[0], lo[0] - 1.0, hi[0] + 1.0):
            d = z[0] - x * s
            self.assertEqual(
                bool(max(d - b) <= min(d + b) + 1.0e-12), bool(lo[0] <= s <= hi[0])
            )

    def test_heat_contrast(self):
        from heat_check import check
        from discrimination import TEMPS, WEIGHTS, FACTOR

        t = np.array(TEMPS, dtype=float)
        h = t * 73 + 50.0
        q = check(h, np.ones((3, 3)) * 100, [40.0] * 3)
        self.assertAlmostEqual(q["Q_J_mol"], 0.0, 9)
        self.assertLess(q["standard_uncertainty_Q_J_mol"], 1.0e-7)
        assert_allclose(q["bounded_Q_J_mol"], [-80, 80])
        c = np.eye(3) * 100
        q = check(h - 0.01 * t**2 / 2, c)
        self.assertAlmostEqual(q["Q_J_mol"], 50.6, 9)
        self.assertAlmostEqual(q["early_minus_late_J_mol_K"], 50.6 / FACTOR, 9)
        self.assertAlmostEqual(
            q["standard_uncertainty_Q_J_mol"], 10 * np.linalg.norm(WEIGHTS)
        )
        for invalid in (
            c[:2],
            -c,
            c + np.array([[0, 0, 0], [2, 0, 0], [0, 0, 0]]),
            np.ones((3, 3)) - np.eye(3) * 0.5,
        ):
            with self.assertRaises(ValueError):
                check(h, invalid)
        with self.assertRaises(ValueError):
            check(h, half_widths=[2, -1, 3])

    def test_all_chords(self):
        from itertools import combinations

        target = 0.0971

        def endpoints(row, scale):
            x, y, w = row
            x, y, w = np.r_[0, x, 1], np.r_[0, y, 0], np.r_[0, w, 0] * scale
            use = x.argsort()
            x, lo, hi = x[use], (y - w)[use], (y + w)[use]
            q = np.isclose(x, target, atol=1.0e-12, rtol=0)
            a, b = (-np.inf, np.inf) if not q.any() else (lo[q][0], hi[q][0])
            x, lo, hi = x[~q], lo[~q], hi[~q]
            assert x[0] == 0 and x[1] > target
            b = min(b, min(target * hi[1:] / x[1:]))
            for i, j in combinations(range(1, len(x)), 2):
                a = max(a, lo[i] + (x[i] - target) * (lo[i] - hi[j]) / (x[j] - x[i]))
            assert a <= b
            for v in (a, b):
                xx, ll, uu = [
                    np.insert(z, 1, f) for z, f in ((x, target), (lo, v), (hi, v))
                ]
                for i, j, k in combinations(range(len(xx)), 3):
                    p = (xx[k] - xx[j]) / (xx[k] - xx[i])
                    assert ll[j] <= p * uu[i] + (1 - p) * uu[k] + 1.0e-8
            return a, b

        for scale, expected in (
            (1.0, 387.10295849),
            (1.25, 208.35551111),
            (1.5, 29.60806372),
        ):
            A, B, C = [endpoints(row, scale) for row in data().values()]
            self.assertAlmostEqual(B[0] - (184 * A[1] + 55 * C[1]) / 239, expected, 7)

    def test_heat_design(self):
        from discrimination import TEMPS
        from heat_check import check

        h = [predict([0.0971, 0, 0.9029], t)["h_mix_J_mol"] for t in TEMPS]
        q = check(h)
        r = rows("design_scenarios", gate="trace", contrast="three_T")[0]
        self.assertAlmostEqual(float(r["central"]), q["Q_J_mol"], 8)
        self.assertTrue(23 < float(r["min"]) < float(r["max"]) < 79)
        v = rows(
            "design_limits",
            gate="trace",
            contrast="three_T",
            curvature_loss=0,
            scale=1.0,
        )[0]
        self.assertAlmostEqual(float(v["data_floor"]), 387.0749215, 5)
        self.assertAlmostEqual(float(v["width_contact"]), 1.431391, 5)

    def test_motif_interval(self):
        z, x = select(1200)
        u = rows("trace_bounds", T=1200, set="all", target=0.2)[0]
        m = float(u["w_hi"])
        self.assertAlmostEqual(m, 0.4244383, 6)
        a, b = [same_T(z, x, 1200, (GATES["trace"], k)) for k in ("off", "flat")]
        e = ((1.0 - m) * a["diff"] + m * b["diff"] - a["bet"]) / a["norm"]
        self.assertAlmostEqual(max(abs(e[a["far"]])), 0.2, 10)

    def test_operators(self):
        for j, x, _, _ in PRINTED:
            t, h, b, _ = points(j, x)
            k = kernel(t, b)
            self.assertTrue((k > 0).all())
            self.assertAlmostEqual(
                float(k @ (np.diff(h) / np.diff(t))), float(slope(t, b) @ h), 7
            )
            q = curvature(t, b)
            assert_allclose([sum(q), q @ t, q @ (t * t)], [0.0, 0.0, 2.0], atol=1.0e-8)

    def test_thermal(self):
        w = necessary()
        self.assertTrue(
            10.7 < w[3] < 10.72 and 1.57 < w[4] < 1.58 and 7.6 < w[5] < 7.62
        )
        self.assertGreater(w[6], 10.4)
        self.assertLess(necessary(1.5, 1.5, 1.5)[3], 2.57)
        assert_allclose(
            np.array(floor(*w[3:5]))[[0, 1, 2]],
            [6.8176833, 214.444336, 21.673495],
            rtol=1.0e-7,
        )

    def test_domains(self):
        # Arbitrary levels and degeneracies. Direct finite sums must satisfy
        # both necessary ratio bounds independently of the energy offset.
        from scipy.special import lambertw

        rng = np.random.default_rng(26027)
        for n in (2, 4, 8, 100):
            for _ in range(50):
                u = rng.uniform(0.0, 14000.0, size=n)
                v = rng.uniform(0.2, 4.0, size=n)
                r = v.sum() / v[u.argmin()]
                p = v * np.exp(-u / np.array([1121.0, 1176.0, 1360.0])[:, None])
                y = p @ u / p.sum(axis=1)
                a, b = np.diff(y) / [55, 184]
                self.assertLessEqual(a / b, ratio(np.ptp(u), True) + 1.0e-7)
                self.assertLessEqual(
                    a / b, ratio(lambertw((r - 1) / np.e).real) + 1.0e-7
                )

    def test_semigrand(self):
        z, x = select(1200.0)
        s = same_T(z, x, 1200, (GATES["trace"], "flat"))
        self.assertEqual((len(x), sum(s["far"])), (89, 2945))
        self.assertTrue((s["bet"] > 0).all())
        u = energy_chords(z, x, s)
        f = x @ np.array([-12.0e3, 30.0e3, -11.0e3])
        q = energy_chords(z, x, dict(s, h=s["h"] + f, h0=s["h0"] - 3 * f))
        assert_allclose(u[2:4], q[2:4], atol=1.0e-8)


class Liquid(unittest.TestCase):
    def test_pure(self):
        for i, x in enumerate(np.eye(3)):
            d = predict(x, 1000.0)
            for k in ("g_ex_J_mol", "h_mix_J_mol", "cp_ex_J_mol_K"):
                self.assertAlmostEqual(d[k], 0.0)
            self.assertAlmostEqual(d["activity_liquid"][i], 1.0)
            self.assertTrue(d["below_liquidus"])

    def test_bad_input(self):
        for x, t in [
            ([1, 1, 0], 1100),
            ([1.0, 0.1, -0.1], 1100),
            (NOMINAL, 732.0),
            (NOMINAL, np.nan),
            ([1.0, 0.0], 990),
        ]:
            with self.assertRaises(ValueError):
                predict(x, t)

    def test_multinomial(self):
        p = np.array([0.11, 0.39])
        law = replace(GATES["trace"], sampling="only6")

        def brute(p):
            a = np.r_[p, 1 - sum(p)]
            y = 0.0
            for d in product(range(3), repeat=6):
                f, g = d.count(0) != 1, d.count(1) != 1
                y += np.prod(a[list(d)]) * (int(f) + int(g) + int(f and g))
            return y

        exact = brute(p) / brute(PIVOT)
        self.assertAlmostEqual(response(p, 932.0, law)[0], exact, 12)

    def test_probability(self):
        for n in ("path", "center", "shared", "frozen"):
            t = np.array([733.0, 922.0, 1100.0, 1312.0])
            k, q = factors(t, n)
            for i, b in enumerate(t):
                u, v = factors(float(b), n)
                assert_allclose(u, k)
                if n != "frozen":
                    assert_allclose(q[:, i, :], v, atol=1.0e-12)
                assert_allclose(v.sum(axis=-1), [1, 0, 0], atol=1.0e-12)

    def test_thermal(self):
        for law in ("trace", "dipole", "pair", "add"):
            m = GATES[law]
            for x, t in [
                (NOMINAL, 770.0),
                (np.array([0.011, 0.979, 0.01]), 1050.0),
                (edge(0.0971, LK), 1121.0),
                (NOMINAL, 1330.0),
            ]:
                h, c, _ = corrected(x, t, m)
                assert_allclose(h, result(x, t, m)[0], atol=1.0e-7)
                g = deriv(lambda T: x @ result(x, T, m)[1] / T, t, 0.2)
                e = deriv(lambda T: result(x, T, m)[0], t, 0.2)
                assert_allclose(h, -t * t * g, atol=1.0e-5)
                assert_allclose(c, e, atol=1.0e-6)

    def test_composition(self):
        for key in ("trace", "pair", "dipole"):
            for t in (773.0, 1072.0, 1340.0):
                m = GATES[key]
                x = NOMINAL
                d = np.array([-0.2, -0.1, 0.3])
                _, mu = result(x, t, m)
                _, _, xx = corrected(x, t, m)
                q = deriv(lambda step: result(x + step * d, t, m)[1], 0.0, 0.0001)
                assert_allclose(xx @ d, q, atol=1.0e-5)
                assert_allclose(x @ xx, 0.0, atol=1.0e-7)
                assert_allclose(xx, xx.T, atol=1.0e-7)

                def extensive(v):
                    z = x + v
                    return z @ result(z / z.sum(), t, m)[1]

                for u, v in zip(np.eye(3), mu):
                    assert_allclose(
                        deriv(lambda y: extensive(y * u), 0.0, 0.0001), v, atol=1.0e-5
                    )

    def test_anchor_and_edges(self):
        for name in ("trace", "pair", "dipole"):
            m = GATES[name]
            x = np.array([NOMINAL, edge(0.0971, LK), edge(0.851, LK)])
            assert_allclose(
                result(x, ANCHOR_T, m)[1],
                result(x, ANCHOR_T, GATES["fixed"])[1],
                atol=1.0e-8,
            )
            for pair in [(0, 1), (1, 2)]:
                z = edge(0.32, pair)
                h, mu = result(z, 1073.0, m)
                hf, muf = result(z, 1073.0, GATES["fixed"])
                assert_allclose(
                    [h, *mu[list(pair)]], [hf, *muf[list(pair)]], atol=1.0e-8
                )
            for T in [750.0, 1121.0, 1320.0]:
                g = response(PIVOT, T, m, True)
                assert_allclose([g[0], g[1], g[3]], [1.0, 0.0, 0.0], atol=1.0e-12)

    def test_batch(self):
        x = edge(np.array([0.0971, 0.512, 0.934]), LK)
        for m in (GATES["trace"], GATES["dipole"]):
            for t in (800.0, 1100.0, 1360.0):
                h, c = binary(x, t, m)
                e = result(x, t, m, PARAMS)[0]
                a, b, _ = corrected(x, t, m)
                assert_allclose(h, e, atol=1.0e-7)
                assert_allclose(h[CENTER], a, atol=1.0e-7)
                assert_allclose(c[CENTER], b, atol=1.0e-7)

    def test_motifs(self):
        for k in ("triangle", "ring", "two_state", "order2"):
            for t in (800.0, 1100.0, 1300.0):
                a, b, c = weight(t, k)
                f, mu, h, cp = term(NOMINAL, t, k)
                self.assertAlmostEqual(f, NOMINAL @ mu)
                self.assertAlmostEqual(weight(732.9, k)[0], 1.0)
                assert_allclose(
                    cp, deriv(lambda v: term(NOMINAL, v, k)[2], t, 0.1), atol=1.0e-7
                )
                assert_allclose(
                    h,
                    -(t**2) * deriv(lambda v: term(NOMINAL, v, k)[0] / v, t, 0.1),
                    atol=1.0e-6,
                )
                assert_allclose(
                    b, t * deriv(lambda v: weight(v, k)[0], t, 0.1), atol=1.0e-7
                )
                assert_allclose(
                    c, t * deriv(lambda v: weight(v, k)[1], t, 0.1), atol=1.0e-7
                )

    def test_invariants(self):
        for name in ("flat", "triangle", "off"):
            x, t, h = invariant(name, model=GATES["trace"])
            self.assertLess(
                abs(
                    drives(x, t, name, tuple(q.ravel() for q in PARAMS), GATES["trace"])
                ).max(),
                1.0e-8,
            )
            self.assertTrue(np.min(h) > 16000.0)

    def test_sodium(self):
        for kind in ("sites", "coupling"):
            for n in [0, 1, 2]:
                f = field(NOMINAL, kind, n, "cold")
                assert_allclose(f(732.9)[:2], [0.0, 0.0], atol=1.0e-8)
                assert_allclose(raw(edge(0.27, LK), 810.0, kind, n), 0.0, atol=1.0e-9)
                assert_allclose(
                    f(1000.0)[2], deriv(lambda t: f(t)[1], 1000.0, 0.2), atol=1.0e-6
                )


class Transfer(unittest.TestCase):
    def test_heavy_spectra(self):
        for j in (3, 4):
            x = np.array([0.13, 0.55, 0.78])
            for key in RULES:
                f = surface(j, x, key)
                tb, th = ht.REF[j]
                assert_allclose(f(tb)[0], ht.prior(j, x, tb)[0], atol=1.0e-7)
                assert_allclose(f(th)[1], refs(j, x)[0], atol=1.0e-7)
                for T in (790.0, 1118.0):
                    assert_allclose(
                        f(T)[1],
                        -T * T * deriv(lambda t: f(t)[0] / t, T, 0.1),
                        atol=1.0e-5,
                    )
                    assert_allclose(
                        f(T)[2], deriv(lambda t: f(t)[1], T, 0.1), atol=1.0e-6
                    )

    def test_latents(self):
        for j in (3, 4):
            for i in (0, 1):
                x, t = junction(j, i)
                for key in ("old", "trace", "coherent", "finite_Tm"):
                    assert_allclose(
                        latent(j, x, t, key), latent_h(j, x, t, key), atol=0.002
                    )

    def test_gap(self):
        x, t = junction(3, 1)
        y, u = junction(3, 0)

        # Independent evaluation with solid chemical potentials imposed
        # through the compound tangent at each junction.
        def solid(T, i):
            li, b, c = ht.fusion(3, T)
            middle = ht.prior(3, 0.5, T)[0] - R * T * np.log(2) - c
            p = -(li, b)[i]
            return np.array([p, 2 * middle - p])[:: 1 - 2 * i]

        f = surface(3, y, "trace")
        val = (
            np.array([y, 1 - y]) @ (t / u * solid(u, 0) - solid(t, 1))
            + f(t)[0]
            - t / u * f(u)[0]
        )
        assert_allclose(val, imposed(3, "trace", [0, 0], t)[0], atol=1.0e-5)
        self.assertTrue(-12 < val < -11)
        self.assertGreater(imposed(3, "trace", [2, -2], t - 2)[0], 0.0)

    def test_contact_reconstruction(self):
        for j in (3, 4):
            a, b, m = build(j, "trace", 2.0, 201, 101)
            for k, x in zip((a, b), (200, 300)):
                assert_allclose(k[2:5, 0], m[1:, x], atol=1.0e-6)
            # Numerical derivative of outer solution with independent mesh.
            for q in (a, b):
                assert_allclose(np.gradient(q[2], q[0])[3:-3], q[3, 3:-3], atol=0.0006)

    def test_transfer_entropy(self):
        for j in (3, 4):
            for key in ("trace", "coherent"):
                for rule in ("local", "match", "supply_local"):
                    x = np.array([0.23, 0.5, 0.81])
                    q, d = offsets(j, key, x, rule)
                    assert_allclose(
                        correction(j, key, np.array([0.0, 1.0]), rule),
                        0.0,
                        atol=1.0e-10,
                    )
                    assert_allclose(q[2, 1], 0.0, atol=1.0e-8)
                    assert_allclose(
                        np.sum(q[:2] * [x, 1 - x], axis=0),
                        correction(j, key, x, rule),
                        atol=1.0e-7,
                    )


class Results(unittest.TestCase):
    def test_balance(self):
        for key, total, failures, repeated in [
            ("fixed", 78, 243, 361),
            ("add", 198, 54, 239),
            ("trace", 306, 0, 54),
            ("dipole", 280, 0, 44),
        ]:
            a = rows("cages_detail", gate=key)
            self.assertEqual(len(a), 441)
            self.assertEqual(sum(float(r["max"]) > 2 for r in a), failures)
            self.assertEqual(sum(float(r["above1p5"]) >= 2 for r in a), repeated)
            self.assertEqual(
                sum(
                    float(r["group_max"]) <= 1
                    and float(r["above1p5"]) <= 1
                    and float(r["max"]) <= 2
                    for r in a
                ),
                total,
            )
            self.assertEqual(int(rows("cages", gate=key)[0]["pass"]), total)
        self.assertEqual(
            int(rows("cages_against_add", gate="trace")[0]["win_max"]), 441
        )

    def test_prediction_matches_rows(self):
        for T, (x, y, b) in data().items():
            v = rows("cages_points", gate="trace", group=f"H{T}")
            h = result(edge(x, LK), float(T), GATES["trace"], CENTRAL)[0]
            assert_allclose([float(r["central"]) for r in v], (h - y) / b, atol=1.0e-8)
        d = predict([0.0971, 0, 0.9029], 1121.0)
        self.assertAlmostEqual(d["h_mix_J_mol"], -1573.39756426, 4)
        self.assertAlmostEqual(d["liquidus_K"], 1089.32282778, 4)

    def test_curves(self):
        for key in ("pair", "trace", "dipole"):
            q = rows("cage_scan", gate=key, nx=200)
            self.assertEqual(len(q), 441)
            for k in ("H_turn_max", "Cp_turn_max", "T_turn_max", "liquidus_turns"):
                self.assertTrue(all(float(r[k]) == 1 for r in q))
            self.assertGreater(min(float(r["Hxx_min"]) for r in q), 0.0)
            self.assertGreater(
                float(rows("cage_certificate", gate=key)[0]["margin"]), 0.0
            )
            self.assertGreater(
                min(float(r["floor"]) for r in rows("loop_certificate", gate=key)), 47.0
            )

    def test_slide_consistency(self):
        self.assertEqual(
            len(
                rows(
                    "secondary_points",
                    gate="trace",
                    motif="flat",
                    basis="nominal",
                    set="Calvet",
                )
            ),
            11,
        )
        for name in ("LiNa", "NaK"):
            d = rows("other_edges", edge=name)
            assert_allclose(
                [float(r["max"]) for r in d], float(d[0]["max"]), atol=1.0e-6
            )

    def test_phase(self):
        r = rows("imbalance_phases", j=3, key="trace", rule="local", sample="historic")[
            0
        ]
        self.assertLess(float(r["max"]), 16.0)
        r = rows(
            "imbalance_phases",
            j=4,
            key="coherent",
            rule="supply_local",
            sample="resolved",
        )[0]
        self.assertGreater(float(r["max"]), 20.0)
        self.assertLess(
            float(
                rows("inverse_limits", j=3, key="trace", offset=0, n=601)[0]["min_rel"]
            ),
            0.0,
        )
        self.assertGreater(
            float(
                rows("inverse_limits", j=3, key="trace", offset=2, n=601)[0]["min_rel"]
            ),
            0.37,
        )


if __name__ == "__main__":
    unittest.main()

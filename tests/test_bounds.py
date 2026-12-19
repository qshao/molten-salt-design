from fractions import Fraction as F
from pathlib import Path
import unittest
from saltbounds.data import observations, load_json
from saltbounds.design import confirm_designs, confirm_assay
from saltbounds.witness import pair
from saltbounds.kernels import piecewise, norm, area
from saltbounds.thermo import heat
from saltbounds.search import predict
from saltbounds.metrics import scores, benchmark
from saltbounds.certificates import certify, phase_splits

root = Path(__file__).resolve().parents[1] / "history"
folder = root / "research-cycles/frontiers/results/forecast"
points = observations()


class Physics(unittest.TestCase):
    def test_units(self):
        self.assertEqual(points["B14"], (F(".1009"), F("1009.15")))
        self.assertEqual(points["B8"][0] - points["B9"][0], F(".001"))

    def test_partials(self):
        fun = piecewise(dict(knots=[0, 1], start=2, slopes=[1]))
        for s in (0, 1):
            self.assertEqual(fun(s, s), 0)
            self.assertEqual(heat(s, s), 0)
        x = F("0.37")
        self.assertEqual(
            (1 - x) * heat(0, x) + x * heat(1, x), (-17570 - 377 * x) * x * (1 - x)
        )
        for f in (fun, heat):
            d = F("1e-7")
            self.assertLess(
                abs(
                    sum(
                        w * (f(s, x + d) - f(s, x - d)) / (2 * d)
                        for s, w in enumerate([1 - x, x])
                    )
                ),
                F("1e-9"),
            )

    def test_absolute_integral(self):
        self.assertEqual(area(F(0), F(1), F(-1), F(0), F(1)), F(".5"))
        with self.assertRaises(ValueError):
            norm([(1, F(".5"), 0)])

    def test_unstable_or_rough(self):
        for k, v in [(-7, 0), (0, 25)]:
            with self.assertRaises(ValueError):
                piecewise(dict(knots=[0, 1], start=k, slopes=[v]), 24, -7)

    def test_ambiguous_order(self):
        self.assertEqual(
            len(phase_splits({"a": (F(".55"), 1), "b": (F(".549"), 2)}, F(".0005"))), 4
        )


class Evidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids, cls.good = confirm_designs(folder)
        cls.train = {k: points[k] for k in cls.ids}

    def test_count(self):
        self.assertEqual(len(self.good), 6)
        self.assertEqual(self.ids, set("B3 B4 B7 B10 B11 B12 B13".split()))
        b = self.good[self.ids]
        self.assertAlmostEqual(float(max(p.radius for p in b.values())), 8.695001489, 8)
        score = scores([p.center - points[k][1] for k, p in b.items()], [2] * 7)
        self.assertAlmostEqual(score["rms"], 2.53026624, 6)
        self.assertEqual(score["within"], 3)

    def test_assay(self):
        self.assertEqual(
            [len(ids) for _, ids, _ in confirm_assay(folder, self.good)], [7, 8, 8]
        )

    def test_new_calculation(self):
        feed = {i: (float(x), float(t)) for i, (x, t) in self.train.items()}
        for k, p in self.good[self.ids].items():
            q, _ = predict(feed, k, float(points[k][0]))
            self.assertAlmostEqual(float(q.center), float(p.center), delta=1e-4)
            self.assertLess(q.radius, 10)

    def test_held_out(self):
        with self.assertRaises(ValueError):
            predict(self.train, "B3", 0.71)

    def test_missing_split_and_negative_weight(self):
        for remove in (True, False):
            proof = next(
                row[0]
                for row in load_json(folder / "design_other.json")["upper"]
                if set(row[0]["train"]) == self.ids
            )
            if remove:
                proof["cases"].pop()
            else:
                case = next(c for c in proof["cases"] if "interval" in c)
                case["interval"][0]["multipliers"][0][-1] = -1
            with self.assertRaises(ValueError):
                certify(proof, self.train, points[proof["key"]][0])

    def test_wrong_witness(self):
        proof = load_json(folder / "design_lower24.json")[0]
        proof["sides"][0]["T"] += 1
        with self.assertRaises(ValueError):
            pair(proof, points)


class Evaluation(unittest.TestCase):
    def test_strict(self):
        score = scores([10, -10, 9], ["nan", 10, 1])
        self.assertEqual((score["strict"], score["widths"], score["within"]), (1, 2, 1))
        for values, widths in [
            ([], None),
            ([1], []),
            ([float("nan")], None),
            ([1], [float("inf")]),
        ]:
            with self.assertRaises(ValueError):
                scores(values, widths)

    def test_panel(self):
        panel = benchmark(root / "research-plan/records.csv")
        self.assertEqual([v["strict"] for v in panel.values()], [245, 256])
        self.assertEqual([v["complete"] for v in panel.values()], [8, 6])
        self.assertAlmostEqual(panel["study38"]["worst"], 60.314948, 5)


class ThermalSensitivity(unittest.TestCase):
    def test_thermal_and_assay_scenarios(self):
        from saltbounds.design import score_predictions

        for file, extra, dx, expected in [
            ("heat_stress", [], 0, 10.164034),
            ("ninth", ["B8", "B2", "B6"], F(".001"), 8.115349),
        ]:
            selected = set("B3 B4 B7 B10 B11 B12 B13".split() + extra)
            case = next(
                r
                for r in load_json(folder / (file + ".json"))
                if r["B"] == 100
                and r["U"] == 800
                and r["dx"] == dx
                and set(r["train"]) == selected
            )
            _, decisions = score_predictions(
                points, case["proofs"], dx=dx, B=100, U=800
            )
            self.assertAlmostEqual(
                max(float(p.radius) for p in decisions.values()), expected, 5
            )

    def test_two_possible_liquids(self):
        witness = next(
            r
            for r in load_json(folder / "opponents.json")
            if r["name"] == "B11" and r["L"] == 24
        )
        witness["train"] = list(points.keys() - {"B11"})
        omitted, separation = pair(witness, points)
        self.assertEqual(omitted, {"B11"})
        self.assertGreater(separation, F("21.81"))

    def test_anchors(self):
        from saltbounds.thermo import drive

        for s, root in enumerate([F("1043.982"), F("883.000")]):
            self.assertTrue(drive(s, F(s), root - F(".001")) > 0)
            self.assertTrue(drive(s, F(s), root + F(".001")) < 0)


class Activities(unittest.TestCase):
    def test_liquidus_inversion(self):
        from saltbounds.activities import coexistence

        a, gamma = coexistence(0, *points["B11"])
        self.assertAlmostEqual(float(a.mid), 0.4639, 4)
        self.assertAlmostEqual(float(gamma.mid), 0.7732, 4)

    def test_li_activity_chord(self):
        from saltbounds.activities import chord

        trio = ["B5", "B4", "B3"]
        low, high = chord(points, trio, 1)
        self.assertTrue(low > 0.08704 and high > low)
        self.assertTrue(chord(points, trio, 1, F("3.225"))[0] > 0)
        self.assertTrue(chord(points, trio, 1, F("3.226"))[0] < 0)
        with self.assertRaises(ValueError):
            chord(points, trio[::-1], 1)

    def test_k_activity_chord(self):
        from saltbounds.activities import chord

        self.assertTrue(chord(points, ["B10", "B8", "B7"], 0)[1] < 0)


class PhaseSplit(unittest.TestCase):
    def test_kcl_830(self):
        from saltbounds.activities import kcl_phase_split

        case = next(
            r
            for r in load_json(folder / "opponents.json")
            if r["name"] == "B11" and r["L"] == 24
        )
        a, b = [piecewise(w, 24, -7) for w in case["sides"]]
        self.assertEqual(kcl_phase_split(a, 0.4, 830, 0.5), (0.0, 0.4))
        solid, x = kcl_phase_split(b, 0.4, 830, 0.5)
        self.assertAlmostEqual(solid, 0.021061615, 8)
        self.assertAlmostEqual(x, 0.4086059, 7)
        self.assertAlmostEqual(x * (1 - solid), 0.4, 12)
        with self.assertRaises(ValueError):
            kcl_phase_split(b, 0.4, 830, 0.405)

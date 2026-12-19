"""Reproduce the calibration, phase and energy checks in the second revision."""

import json
from pathlib import Path
import unittest
import numpy as np
from saltbounds import thermal_path as tp
from saltbounds.data import observations, primaries
from saltbounds.decisions import (
    calibration,
    paired,
    design,
    set1,
    contraction,
    interval,
)
from saltbounds.fusion_tests import latent_bounds, heating_path, loading_sensitivity
from saltbounds.properties import Family, intersection, events
from saltbounds.scenarios import Example, candidate


class MeasurementTests(unittest.TestCase):
    def test_last_crystals_and_b14(self):
        self.assertEqual(primaries(), {f"B{i}": int(i <= 6) for i in range(1, 15)})
        keep = set(events()) - {"B14"}
        self.assertEqual(tuple(map(float, interval(keep))), (624.15, 626.15))
        for mode, probe in [("fixed", ".5821"), ("printed", ".58225")]:
            f = Family(mode, mesh=200, onset=intersection(2.3), probe=probe)
            e = candidate(f, f.activity(".582", 0, 900).times(-1))
            self.assertLess(e.check(keep)["early_max"], 2)
            self.assertGreater(e.check()["early_max"], 2)

    def test_references(self):
        rows = {r["objective"]: r for r in calibration(200)}
        self.assertLess(rows["Li displacement"]["hi"], 0)
        bound = rows["both references"]["width"]
        self.assertTrue(138 < bound < 139)
        (a, _), (b, _) = paired("calibration")
        self.assertTrue(111 < b["H582"] - a["H582"] < bound)
        for k in ["Kref", "Liref"]:
            self.assertEqual(a[k], b[k])

    def test_b11(self):
        (a, left), (b, right) = paired("B11")
        for r, e in ((a, left), (b, right)):
            self.assertEqual(set(e.f.points), set(observations()) - {"B11"})
            self.assertLess(max(r["early_max"], r["final_max"]), 2)
            self.assertGreater(abs(r["T"] - 826.15), 2)
            self.assertAlmostEqual(r["xL830"] * (1 - r["solid830"]), 0.4)
        self.assertTrue(a["T"] < 830 < b["T"])
        self.assertEqual(a["solid830"], 0)
        self.assertAlmostEqual(b["solid830"], 0.01946, places=5)
        np.testing.assert_array_equal(left.v[-2:], right.v[-2:])

    def test_both_events(self):
        (a, _), (b, _) = paired("set1")
        self.assertGreater((b["T"] - a["T"]) / 2 + 2, 10.12)
        rows = design()
        self.assertEqual({r["key"] for r in rows}, set(observations()) - set(set1))
        self.assertEqual(max(r["radius"] for r in rows), 8.55)
        err = np.array([r["error"] for r in rows])
        self.assertAlmostEqual(max(abs(err)), 4.5)
        self.assertAlmostEqual(np.mean(err**2) ** 0.5, 2.60, places=2)

    def test_contracted_intervals(self):
        for assay in (None, ".251"):
            a = contraction(assay, 0.9975, (".5822", ".5832"))
            b = contraction(assay, 0.975, (".582351", ".582951"))
            self.assertTrue(b["upper"] < 970 < 1000 < a["gap"])


class ThermalTests(unittest.TestCase):
    def test_heat_and_phase_balance(self):
        bounds = latent_bounds()
        f = Family("shared", mesh=200, onset=intersection(2), probe=".5824")
        e = candidate(f, f.activity(".582", 0, 900).times(-1))
        q = heating_path(e)["first_Jmol"]
        self.assertTrue(bounds["latent_lo"] < q < bounds["latent_hi"])
        self.assertAlmostEqual(q, 16756.26, places=2)
        for z in (0.58, 0.587):
            r = heating_path(e, z)
            self.assertAlmostEqual(r["first_Jmol"], q * r["first_fraction"])
            solid = float(z > r["xe"])
            self.assertAlmostEqual(z, solid + (r["xe"] - solid) * r["first_fraction"])
            self.assertGreater(r["residual_Jmol"], 0)

    def test_capsule(self):
        r = loading_sensitivity()
        self.assertTrue(186 < r["gap_Jmol"] < 187)
        self.assertAlmostEqual(r["gap_Jmol"], 110 * r["differential_mol"])
        self.assertAlmostEqual(r["low_Jmol"] * 132.4, r["high_Jmol"] * 38.5)
        self.assertAlmostEqual(r["NBS_Jmol"], 13095.92)

    def test_gibbs_helmholtz(self):
        for t in (625, 900, tp.T0):
            u, h = 1 / t, 1e-9
            diff = (tp.Q(1 / (u + h)) - tp.Q(1 / (u - h))) / (2 * h)
            self.assertAlmostEqual(diff, t - tp.T0, places=5)

    def test_saved_temperature_examples(self):
        root = Path(__file__).resolve().parents[1] / "results"
        rows = {}
        for r in json.loads((root / "thermal_curves.json").read_text()):
            name, c = r["name"], r["c"]
            row = tp.verified(r["values"], c, r["grid"], fixed=name.startswith("fixed"))
            if name == "both":
                self.assertLess(row["earlier"], 2)
            rows[name, c] = row
        self.assertEqual(len(rows), 9)
        self.assertAlmostEqual(
            rows["variable", 7]["aHot"], rows["fixed", 0]["aHot"], places=10
        )
        self.assertGreater(rows["variable", 7]["cp_rms"], rows["variable", 0]["cp_rms"])
        self.assertLess(rows["both", 7]["latent"], 15000)

    def test_reject_bad_thermal_data(self):
        for values, g in [
            ([1] * 5, [0, 1]),
            ([1] * 5 + [np.nan], [0, 1]),
            ([1] * 8, [0, 0, 1]),
        ]:
            with self.assertRaisesRegex(ValueError, "thermal curve data"):
                tp.verified(values, 7, g)

    def test_saved_pairs(self):
        root = Path(__file__).resolve().parents[1] / "results"
        records = json.loads((root / "pair_curves.json").read_text())
        self.assertEqual(len(records), 6)
        data = observations()
        for r in records:
            train = {k: data[k] for k in r["train"]}
            f = Family("shared", mesh=200, train=train, probe=".5824")
            self.assertEqual(list(map(str, f.grid)), r["grid"])
            row = Example(f, r["values"]).check(train)
            if r["case"] != "set1":
                self.assertLess(row["early_max"], 2)

"""The clean rebuild must detect stale, absent or materially different results."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from tools.reproduce import check_results, compare


class Reproduction(unittest.TestCase):
    def test_numerical_tolerance(self):
        compare({"T": [830.000000001]}, {"T": [830.0]}, "phase")
        for changed in [830.001, float("nan"), float("inf"), "830.0"]:
            with self.assertRaises(ValueError):
                compare({"T": [830.0]}, {"T": [changed]}, "phase")

    def test_fields_and_phases(self):
        for changed in [{"solid": "LiCl"}, {"salt": "KCl"}, {}]:
            with self.assertRaises(ValueError):
                compare({"solid": "KCl"}, changed, "case")

    def test_missing_outputs_and_exact_comparison(self):
        with TemporaryDirectory() as tmp:
            expected, actual = (Path(tmp) / s for s in ("expected", "actual"))
            expected.mkdir()
            actual.mkdir()
            (expected / "series.csv").write_text("salt,T\nKCl,830\n")
            with self.assertRaises(ValueError):
                check_results(expected, actual)
            (actual / "series.csv").write_text("salt,T\nKCl,830.00000001\n")
            check_results(expected, actual)
            with self.assertRaises(ValueError):
                check_results(expected, actual, exact=True)

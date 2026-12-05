"""Cross-platform regressions for finite permutations, diagnostics and canonical inputs."""
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
from reproduce import compare_csv
from statistical_utils import cluster_wild_p, inclusive_tail_threshold, residual_spearman


class NumericalPortabilityTests(unittest.TestCase):
    def test_tiny_exceedance_differences_count_as_ties(self):
        exact = 1.1
        ties = np.array([np.nextafter(exact, 0), exact, exact + 1e-15, exact - 1e-10])
        np.testing.assert_array_equal(ties >= inclusive_tail_threshold(exact),
                                      [True, True, True, False])

    def test_shared_wild_kernel_matches_direct_ols_for_hc2_hc3_and_fixed_signs(self):
        rng = np.random.default_rng(502)
        cluster = np.repeat(np.arange(6), 2)
        x0 = np.column_stack([np.ones(12), np.arange(12) < 5])
        x1 = np.column_stack([x0, np.arange(12) % 3 == 1, np.arange(12) % 3 == 2])
        y = rng.normal(size=(12, 3))
        m0, m1 = [np.eye(12) - x @ np.linalg.pinv(x) for x in (x0, x1)]
        eff, resid = 2, 8

        def direct_f(z):
            ss = [np.sum((z - x @ np.linalg.lstsq(x, z, rcond=None)[0])**2)
                  for x in (x0, x1)]
            return ((ss[0] - ss[1]) / eff) / (ss[1] / resid)

        observed = direct_f(y)
        signs = np.random.default_rng(408).choice((-1., 1.), (331, 6))
        for adjustment, exponent in (("HC2", .5), ("HC3", 1.)):
            residual = (m0 @ y) / np.diag(m0)[:, None]**exponent
            fitted = y - m0 @ y
            count = sum(direct_f(fitted + residual * w[cluster, None]) >= observed - 1e-13
                        for w in signs)
            expected = (1 + count) / (1 + len(signs))
            for batch in (1, 17, 400):
                actual = cluster_wild_p(y, m0, m1, cluster, eff, resid, len(signs),
                                        np.random.default_rng(408), adjustment=adjustment,
                                        batch_size=batch)
                self.assertEqual(actual, expected)
                fixed = cluster_wild_p(y, m0, m1, cluster, eff, resid, len(signs), None,
                                       adjustment=adjustment, batch_size=batch, signs=signs)
                self.assertEqual(fixed, expected)

    def test_analytically_tied_residuals_receive_average_ranks(self):
        x = pd.Series([0., .1, .1 + 2e-16, .1 - 1e-16, .4])
        y = pd.Series([1, 2, 1, 5, 4])
        expected = np.corrcoef([1, 3, 3, 3, 5], y.rank())[0, 1]
        self.assertAlmostEqual(residual_spearman(x, y), expected)
        self.assertTrue(np.isnan(residual_spearman(pd.Series([.1, .1]), pd.Series([1, 2]))))

    def test_partial_integer_column_keeps_uint64_and_missingness(self):
        with tempfile.TemporaryDirectory() as folder:
            a, b = Path(folder) / "a.csv", Path(folder) / "b.csv"
            a.write_text("row,seed\n1,18446744073709551614\n2,\n")
            b.write_text("row,seed\n1,18446744073709551615\n2,\n")
            self.assertEqual(compare_csv(a, b)["different_columns"], ["seed"])
            b.write_text("row,seed\n1,18446744073709551614\n2,1\n")
            self.assertEqual(compare_csv(a, b)["different_columns"], ["seed"])

    def test_reference_corrections_are_limited_to_one_verified_cell(self):
        with tempfile.TemporaryDirectory() as folder:
            original = Path(folder) / "original.csv"
            regenerated = Path(folder) / "regenerated.csv"
            original.write_text("marker,analysis,p\nY,first,0.40\nY,second,0.51\nmtDNA,first,0.29\n")
            regenerated.write_text("marker,analysis,p\nY,first,0.41\nY,second,0.51\nmtDNA,first,0.29\n")
            correction = pd.DataFrame([{"marker": "Y", "analysis": "first", "column": "p",
                                        "archived": .40, "corrected": .41}])
            self.assertEqual(compare_csv(original, regenerated)["status"], "different")
            self.assertEqual(compare_csv(original, regenerated, corrections=correction)["status"], "match")
            regenerated.write_text("marker,analysis,p\nY,first,0.41\nY,second,0.50\nmtDNA,first,0.29\n")
            self.assertEqual(compare_csv(original, regenerated, corrections=correction)["status"], "different")
            correction.loc[0, "archived"] = .28
            with self.assertRaisesRegex(ValueError, "does not match"):
                compare_csv(original, regenerated, corrections=correction)


if __name__ == "__main__":
    unittest.main()

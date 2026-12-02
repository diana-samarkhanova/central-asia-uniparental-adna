"""Cross-platform regressions for finite permutations, diagnostics and canonical inputs."""
import hashlib
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
sys.path.insert(0, str(ROOT / "analysis_extensions/review_revision_v4_3"))
from calibrate_revised_models import fixed_plan_input
from reproduce import compare_csv
from source_provenance import original_hashes, source_hash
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

    def test_four_production_entry_points_agree_on_same_eligible_profiles(self):
        from run_analysis import site_cluster_wild_period_test
        import run_revised_sensitivities as review
        import run_stat_extensions as ext
        from calibrate_revised_models import FixedDesign, PROFILE_PATH
        profiles = pd.read_csv(PROFILE_PATH)
        table = profiles[(profiles.marker == "mtDNA") & (profiles.minimum_calls == 2)].copy()
        hcols = [k for k in table if k.startswith("h_") and table[k].notna().all()]
        eligible = table[[k for k in table if not k.startswith("h_")] + hcols]
        effect = ext.period_effect_matrix(eligible, ext.BIN_LABELS)

        def rng():
            return np.random.default_rng(1599)

        source = site_cluster_wild_period_test(eligible.rename(columns={"time_group": "analysis_bin"}), 399, rng())
        extension = ext.cluster_wild_test(eligible, effect, 399, rng(), "period")
        revision = review.analyze_model(eligible, 399, rng())
        fixed = FixedDesign.from_table(eligible)
        calibration = fixed.p_value(fixed.response, 399, rng(), batch_size=37)
        np.testing.assert_array_equal([extension["raw_cluster_wild_p"], revision["raw_cluster_wild_p"],
                                       calibration[0]], [source["cluster_wild_p"]] * 3)
        np.testing.assert_allclose([source["pseudo_f"], extension["pseudo_f"], revision["pseudo_f"]],
                                   calibration[1], rtol=1e-11)

    def test_analytically_tied_residuals_receive_average_ranks(self):
        x = pd.Series([0., .1, .1 + 2e-16, .1 - 1e-16, .4])
        y = pd.Series([1, 2, 1, 5, 4])
        expected = np.corrcoef([1, 3, 3, 3, 5], y.rank())[0, 1]
        self.assertAlmostEqual(residual_spearman(x, y), expected)
        self.assertTrue(np.isnan(residual_spearman(pd.Series([.1, .1]), pd.Series([1, 2]))))

    def test_plan_allows_equivalent_serialization_but_never_uses_unpinned_input(self):
        with tempfile.TemporaryDirectory() as temp:
            frozen, new = Path(temp) / "frozen.csv", Path(temp) / "new.csv"
            frozen.write_bytes(b"name,estimate\na,0.25\n")
            expected = hashlib.sha256(frozen.read_bytes()).hexdigest()
            new.write_bytes(b"name,estimate\r\na,0.25000000000000006\r\n")
            self.assertEqual(fixed_plan_input(new, frozen, expected), frozen)
            new.write_bytes(b"name,estimate\na,0.2501\n")
            with self.assertRaisesRegex(ValueError, "differs"):
                fixed_plan_input(new, frozen, expected)
            frozen.write_bytes(new.read_bytes())
            with self.assertRaisesRegex(ValueError, "checksum mismatch"):
                fixed_plan_input(new, frozen, expected)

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

    def test_a_changed_historical_manifest_cannot_attest_old_source(self):
        frozen = ROOT / "results/aadr-v66p1_2026-07-25/analysis_manifest.json"
        script = ROOT / "analysis/run_analysis.py"
        original = original_hashes()["analysis/run_analysis.py"]
        self.assertEqual(source_hash(script, frozen), original)
        with tempfile.TemporaryDirectory() as folder:
            modified = Path(folder) / frozen.name
            modified.write_bytes(frozen.read_bytes() + b" ")
            self.assertEqual(source_hash(script, modified), hashlib.sha256(script.read_bytes()).hexdigest())
            self.assertNotEqual(source_hash(script, modified), original)

    def test_repeated_site_statistic_agrees_with_direct_design_shuffle(self):
        from run_analysis import BIN_LABELS, repeated_site_period_test

        # The first site spans three periods. Using P instead of its inverse to
        # permute the response would disagree for non-self-inverse permutations.
        site = np.array(["a", "a", "a", "b", "b", "c", "c", "d", "d", "d"])
        periods = np.array([0, 1, 2, 0, 2, 1, 2, 0, 1, 2])
        y = np.array([[1., 0], [0, 1], [.5, .5], [1, 0], [.6, .4],
                      [0, 1], [.4, .6], [.2, .8], [0, 1], [1, 0]])
        table = pd.DataFrame({"country": "X", "site": site, "analysis_bin": np.array(BIN_LABELS)[periods],
                              "h_A": y[:, 0], "h_B": y[:, 1]})
        reduced = np.column_stack([site == s for s in np.unique(site)]).astype(float)
        sse0 = np.sum((y - reduced @ np.linalg.lstsq(reduced, y, rcond=None)[0])**2)
        def direct(labels):
            full = np.column_stack([reduced, labels == 1, labels == 2])
            sse1 = np.sum((y - full @ np.linalg.lstsq(full, y, rcond=None)[0])**2)
            return ((sse0 - sse1) / 2) / (sse1 / (len(y) - np.linalg.matrix_rank(full)))
        fp = direct(periods)
        rng = np.random.default_rng(292)
        tail = 0
        for _ in range(193):
            shuffled = periods.copy()
            for key in sorted(set(site)):
                shuffled[site == key] = rng.permutation(periods[site == key])
            tail += direct(shuffled) >= fp - 1e-13
        out = repeated_site_period_test(table, 193, np.random.default_rng(292))
        self.assertAlmostEqual(out["repeated_site_pseudo_f"], fp)
        self.assertEqual(out["repeated_site_permutation_p"], (tail + 1) / 194)


if __name__ == "__main__":
    unittest.main()

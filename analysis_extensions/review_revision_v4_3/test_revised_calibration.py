"""Independent algebra, frozen-result and simulation-domain checks."""
import importlib.util
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location('revised_calibration_under_test', HERE/'calibrate_revised_models.py')
cal = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = cal
SPEC.loader.exec_module(cal)


class RevisedCalibrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.profiles = pd.read_csv(cal.PROFILE_PATH)
        cls.references = pd.read_csv(cal.REFERENCE_PATH)
        cls.designs = {}
        for marker in ('mtDNA', 'Y'):
            for minimum in (2, 3):
                table = cls.profiles[(cls.profiles.marker == marker)&(cls.profiles.minimum_calls == minimum)]
                cls.designs[marker, minimum] = cal.FixedDesign.from_table(table)

    def test_four_designs_match_frozen_outputs_and_original_random_streams(self):
        for (marker, minimum), design in self.designs.items():
            with self.subTest(marker=marker, minimum=minimum):
                reference = self.references[(self.references.marker == marker)&(self.references.minimum_calls == minimum)].iloc[0]
                row = cal.parity_row(design, marker, minimum, reference)
                self.assertTrue(row['parity_passed'])
                # F and partial R² must have the exact partial-model identity.
                f, r2 = design.statistics(design.response)
                self.assertAlmostEqual(r2, f*design.df_effect/(f*design.df_effect+design.df_resid), places=12)

    def test_cluster_shortcut_matches_explicit_null_response_ols(self):
        design = self.designs['mtDNA', 2]
        response = design.response
        x0 = cal.design_matrix(design.table, False)
        x1 = cal.design_matrix(design.table, True)
        def direct_f(y):
            e0 = y-x0@np.linalg.lstsq(x0, y, rcond=None)[0]
            e1 = y-x1@np.linalg.lstsq(x1, y, rcond=None)[0]
            s0, s1 = np.sum(e0**2), np.sum(e1**2)
            return ((s0-s1)/design.df_effect)/(s1/design.df_resid)
        expected_f = direct_f(response)
        fitted = x0@np.linalg.lstsq(x0, response, rcond=None)[0]
        leverage = np.diag(x0@np.linalg.pinv(x0))
        hc2 = (response-fitted)/np.sqrt(1-leverage[:, None])
        rng = np.random.default_rng(974)
        extreme = 0
        for _ in range(199):
            signs = rng.choice((-1., 1.), size=design.n_clusters)
            star = fitted+hc2*signs[design.cluster_index, None]
            extreme += direct_f(star) >= expected_f
        actual_p, actual_f, _ = design.p_value(response, 199, np.random.default_rng(974), 37)
        self.assertAlmostEqual(actual_f, expected_f, places=12)
        self.assertEqual(actual_p, (extreme+1)/200)

    def test_response_rotation_and_country_translation_preserve_effect(self):
        design = self.designs['Y', 3]
        rng = np.random.default_rng(288)
        rotation, _ = np.linalg.qr(rng.standard_normal((design.response.shape[1], design.response.shape[1])))
        shifted = design.response@rotation+design.q0@rng.standard_normal((design.q0.shape[1], design.response.shape[1]))
        np.testing.assert_allclose(design.statistics(shifted), design.statistics(design.response), atol=1e-12)
        p1 = design.p_value(design.response, 99, np.random.default_rng(81), 17)[0]
        p2 = design.p_value(shifted, 99, np.random.default_rng(81), 17)[0]
        self.assertEqual(p1, p2)

    def test_inner_batch_size_does_not_change_random_draws(self):
        design = self.designs['Y', 2]
        results = [design.p_value(design.response, 299, np.random.default_rng(419), batch)
                   for batch in (1, 37, 299)]
        for result in results[1:]:
            self.assertEqual(result, results[0])

    def test_named_streams_are_order_independent(self):
        first = cal.named_rng(20260914, 'mtDNA:min2:multinomial:outer').integers(0, 100000, 20)
        cal.named_rng(20260914, 'Y:min3:multinomial:outer').integers(0, 100000, 300)
        second = cal.named_rng(20260914, 'mtDNA:min2:multinomial:outer').integers(0, 100000, 20)
        np.testing.assert_array_equal(first, second)

    def test_count_nulls_respect_simplex_and_observed_integer_profile_sizes(self):
        for key, design in self.designs.items():
            null = cal.CountNull.estimate(design)
            for scenario in ('multinomial', 'dirichlet_multinomial'):
                with self.subTest(design=key, scenario=scenario):
                    response = cal.simulate_response(scenario, design, null, np.random.default_rng(276))
                    self.assertTrue(np.all(response >= 0))
                    np.testing.assert_allclose(np.sum(response**2, axis=1), 1., atol=1e-12)
                    counts = response**2*design.table.n_calls.to_numpy()[:, None]
                    np.testing.assert_allclose(counts, np.rint(counts), atol=1e-12)

    def test_wilson_interval_known_boundaries_and_centre(self):
        self.assertAlmostEqual(cal.wilson_interval(0, 1000)[0], 0., places=15)
        self.assertAlmostEqual(cal.wilson_interval(0, 1000)[1], .003826758485555, places=12)
        low, high = cal.wilson_interval(500, 1000)
        self.assertAlmostEqual(low+high, 1., places=12)
        with self.assertRaises(ValueError):
            cal.wilson_interval(1, 0)

if __name__ == '__main__':
    unittest.main()

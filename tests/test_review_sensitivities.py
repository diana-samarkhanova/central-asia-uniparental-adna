"""Behavioral checks for the rebuilt-profile review sensitivity analyses."""
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis_extensions/review_revision_v4_3"))
import run_revised_sensitivities as revision


class RebuiltProfileSensitivityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = revision.load_data(revision.INPUT)
        cls.specs = revision.marker_specs(cls.data)

    def test_direct_date_filter_does_not_reuse_full_sample_profiles(self):
        source = pd.DataFrame({
            "country": ["A"] * 4, "locality": ["S1", "S1", "S2", "S2"],
            "analysis_bin": [revision.ext.BIN_LABELS[0]] * 4,
            "year_ce": [-3000.] * 4, "publication": ["P1", "P2", "P1", "P1"],
            "call": ["H", "C", "H", "H"], "direct_date": [True, False, True, True],
        })
        full = revision.ext.site_profile_table(source, "call", ["H", "C"], 2)
        dates = revision.ext.site_profile_table(source.loc[source.direct_date], "call", ["H", "C"], 2)
        study = revision.ext.site_profile_table(source.loc[source.publication != "P2"], "call", ["H", "C"], 2)
        self.assertEqual(len(full), 2)
        self.assertEqual(dates.site.tolist(), ["S2"])
        self.assertEqual(study.site.tolist(), ["S2"])
        self.assertEqual(dates.n_calls.tolist(), [2])
        # The absent C category remains an explicit zero coordinate.
        self.assertEqual(dates.p_C.tolist(), [0.0])

    def test_primary_y_singleton_country_exclusion_is_explicit(self):
        column, categories = self.specs["Y"]
        profiles = revision.ext.site_profile_table(self.data, column, categories, 2)
        retained, dropped = revision.prepare_country_profiles(profiles)
        self.assertEqual(len(profiles), 49)
        self.assertEqual(len(retained), 48)
        self.assertEqual(dropped, ["Tajikistan"])
        self.assertEqual(int(profiles.n_calls.sum()), 160)
        self.assertEqual(int(retained.n_calls.sum()), 156)

    def test_profile_signature_ignores_unused_publication_metadata(self):
        column, categories = self.specs["Y"]
        profiles = revision.build_profiles(self.data, column, categories, 2)
        retained, _ = revision.prepare_country_profiles(profiles)
        changed = retained.copy()
        changed["publication"] = "different-unused-label"
        self.assertEqual(revision.fitted_profile_signature(retained), revision.fitted_profile_signature(changed))
        changed.loc[0, "h_R"] += .01
        self.assertNotEqual(revision.fitted_profile_signature(retained), revision.fitted_profile_signature(changed))

    def test_empty_eligible_subset_reports_nonestimability(self):
        column, categories = self.specs["Y"]
        profiles = revision.build_profiles(self.data.iloc[:0], column, categories, 2)
        retained, dropped = revision.prepare_country_profiles(profiles)
        result = revision.analyze_model(retained, 19, np.random.default_rng(1))
        self.assertEqual(dropped, [])
        self.assertEqual(result["n_analyzed_profiles"], 0)
        self.assertFalse(result["valid"])
        self.assertTrue(np.isnan(result["raw_cluster_wild_p"]))

    def test_publication_unit_leverage_is_not_repaired_by_deletion(self):
        column, categories = self.specs["mtDNA"]
        profiles = revision.ext.site_profile_table(self.data, column, categories, 2)
        # Saturate the nuisance factor with one distinct label per profile.
        profiles["publication"] = [f"P{i}" for i in range(len(profiles))]
        result = revision.analyze_model(profiles, 19, np.random.default_rng(73), publication=True)
        self.assertEqual(result["n_analyzed_profiles"], len(profiles))
        self.assertEqual(result["n_unit_reduced_leverage_profiles"], len(profiles))
        self.assertFalse(result["valid"])
        self.assertTrue(np.isnan(result["raw_cluster_wild_p"]))
        self.assertEqual(result["wild_resamples_completed"], 0)

    def test_missing_marker_keeps_prespecified_two_hypothesis_family(self):
        frame = pd.DataFrame({"scenario": ["X", "X"], "marker": ["mtDNA", "Y"],
                              "raw_cluster_wild_p": [np.nan, .03]})
        adjusted = revision.paired_holm(frame, ["scenario"])
        self.assertTrue(np.isnan(adjusted.holm_two_marker_p.iloc[0]))
        self.assertEqual(adjusted.holm_two_marker_p.iloc[1], .06)

    def test_rank_increment_uses_observed_design_not_nominal_eight_bins(self):
        column, categories = self.specs["Y"]
        profiles = revision.ext.site_profile_table(self.data, column, categories, 3)
        retained, _ = revision.prepare_country_profiles(profiles)
        result = revision.analyze_model(retained, 19, np.random.default_rng(1), perform_test=False)
        self.assertEqual(result["rank_reduced"], 4)
        self.assertEqual(result["rank_full"], 10)
        self.assertEqual(result["df_effect"], 6)
        self.assertEqual(result["df_resid"], 12)
        self.assertAlmostEqual(result["iid_rank_reference_r2"], 1/3)


if __name__ == "__main__":
    unittest.main()

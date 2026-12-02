"""Regression tests for missing hypotheses and bounded statistical resampling."""

from __future__ import annotations

import importlib.util
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
import run_analysis as main
from statistical_utils import BootstrapAttemptBudget, holm_pvalues

_spec = importlib.util.spec_from_file_location(
    "robustness_extension", ROOT / "analysis_extensions/statistical_extensions_v4/run_stat_extensions.py"
)
ext = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ext)


def synthetic_profiles() -> pd.DataFrame:
    """Three clusters, with the last period represented only by cluster C."""
    return pd.DataFrame(
        [
            {
                "country": "Kazakhstan", "locality": f"site_{site}",
                "analysis_bin": period, "molecular_sex": "M",
                "mt_l1_pooled": "A" if (i + site) % 2 else "B",
                "y_l1_pooled": "C" if (i + 2 * site) % 3 else "D",
            }
            for i, period in enumerate(main.BIN_LABELS)
            for site in (range(3) if i < len(main.BIN_LABELS) - 1 else [2])
        ]
    )


def zero_adjustments() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "marker": marker, "transition": f"{first} -> {second}",
                "null_expected_tv_noise_floor": 0.0, "working_model_estimated_bias": 0.0,
                "observed_site_balanced_tv": 0.5, "noise_floor_subtracted_tv": 0.5,
                "parametric_bias_corrected_tv": 0.5,
            }
            for marker in ["mtDNA", "Y"]
            for first, second in zip(main.BIN_LABELS[:-1], main.BIN_LABELS[1:])
        ]
    )


class RejectingRng:
    """Always omits the only cluster contributing to the final period."""
    def __init__(self) -> None:
        self.calls = 0

    def multinomial(self, size, probabilities):
        self.calls += 1
        return np.array([size, 0, 0])


class HolmRobustnessTests(unittest.TestCase):
    def test_missing_hypothesis_is_retained_in_default_family(self) -> None:
        np.testing.assert_allclose(
            holm_pvalues([0.01, np.nan, 0.30]), [0.03, np.nan, 0.60], equal_nan=True
        )

    def test_explicit_family_size_is_not_silently_shrunk(self) -> None:
        self.assertEqual(holm_pvalues([0.01], family_size=2).tolist(), [0.02])
        np.testing.assert_allclose(
            ext.holm([0.01, np.nan], family_size=2), [0.02, np.nan], equal_nan=True
        )
        np.testing.assert_allclose(
            holm_pvalues([0.01, np.nan, 0.30], family_size=2),
            [0.02, np.nan, 0.30], equal_nan=True,
        )

    def test_empty_and_all_missing_families_stay_missing(self) -> None:
        self.assertEqual(holm_pvalues([]).size, 0)
        self.assertTrue(np.isnan(holm_pvalues([np.nan, np.nan])).all())
        nullable = pd.Series([pd.NA, 0.01], dtype="Float64")
        np.testing.assert_allclose(ext.holm(nullable), [np.nan, 0.02], equal_nan=True)

    def test_invalid_p_values_and_family_sizes_fail(self) -> None:
        for value in [-0.001, 1.001, np.inf, -np.inf]:
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, "p values"):
                holm_pvalues([0.01, value])
        for size in [-1, 0, 1.5, True]:
            with self.subTest(size=size), self.assertRaisesRegex(ValueError, "family_size"):
                holm_pvalues([0.01], family_size=size)
        with self.assertRaisesRegex(ValueError, "one-dimensional"):
            holm_pvalues([[0.01], [0.02]])

    def test_series_labels_name_and_duplicate_indices_are_preserved(self) -> None:
        for index in [["mtDNA", "Y", "Y"], [10, 4, 10]]:
            with self.subTest(index=index):
                values = pd.Series([0.01, np.nan, 0.30], index=index, name="raw_p")
                expected = pd.Series([0.03, np.nan, 0.60], index=index, name="raw_p")
                actual = main.holm_adjust(values)
                pd.testing.assert_series_equal(actual, expected)
                frame = values.to_frame()
                frame["adjusted"] = actual
                np.testing.assert_allclose(frame.adjusted, expected, equal_nan=True)

    def test_ties_and_boundaries_obey_holm_step_down(self) -> None:
        np.testing.assert_allclose(
            holm_pvalues([1.0, 0.01, 0.01, 0.0, 0.40]), [1.0, 0.04, 0.04, 0.0, 0.80]
        )

    def test_reachable_nonestimable_marker_does_not_get_invented_p(self) -> None:
        table = pd.DataFrame(
            {
                "country": ["Kazakhstan"] * 4, "site": ["S1", "S2", "S3", "S4"],
                "analysis_bin": [main.BIN_LABELS[0]] * 2 + [main.BIN_LABELS[1]] * 2,
                "n_calls": [2] * 4, "h_A": [1.0, 0.7, 0.5, 0.8],
                "h_B": [0.0, np.sqrt(0.51), np.sqrt(0.75), 0.6],
            }
        )
        invalid = main.site_cluster_wild_period_test(table, 9, np.random.default_rng(1))
        self.assertFalse(invalid["inference_valid"])
        values = pd.Series([0.01, invalid["cluster_wild_p"]], index=["mtDNA", "Y"])
        result = main.holm_adjust(values, family_size=2)
        self.assertEqual(result.loc["mtDNA"], 0.02)
        self.assertTrue(np.isnan(result.loc["Y"]))

    def test_extension_grouped_assignment_uses_positions(self) -> None:
        frame = pd.DataFrame({"p": [0.3, 0.2224, 0.4, 0.5, 0.007]})
        frame["adjusted"] = np.nan
        idx = [1, 4]
        actual = ext.holm(frame.loc[idx, "p"], family_size=2)
        self.assertIsInstance(actual, np.ndarray)
        frame.loc[idx, "adjusted"] = actual
        np.testing.assert_array_equal(frame.loc[idx, "adjusted"], [0.2224, 0.014])
        self.assertTrue(frame.loc[[0, 2, 3], "adjusted"].isna().all())

    def test_all_twelve_released_families_retain_adjusted_numbers(self) -> None:
        checks = 0
        folder = ROOT / "results/aadr-v66p1_2026-07-25/tables"
        for filename, columns in [
            ("global_composition_cluster_tests.csv", [
                ("cluster_wild_p", "holm_cluster_wild_p"),
                ("repeated_site_permutation_p", "holm_repeated_site_p"),
            ]),
            ("composition_dispersion_cluster_tests.csv", [("cluster_wild_p", "holm_cluster_wild_p")]),
        ]:
            table = pd.read_csv(folder / filename)
            for raw, adjusted in columns:
                np.testing.assert_allclose(main.holm_adjust(table[raw]), table[adjusted], rtol=0, atol=1e-15)
                checks += 1
        folder = ROOT / "analysis_extensions/statistical_extensions_v4/results"
        for filename, groups, adjusted in [
            ("stable_profile_cluster_tests.csv", ["minimum_calls"], "holm_within_threshold_p"),
            ("continuous_time_cluster_tests.csv", ["effect", "minimum_calls"], "holm_within_minimum_and_time_basis_p"),
        ]:
            table = pd.read_csv(folder / filename)
            for _, group in table.groupby(groups):
                np.testing.assert_allclose(
                    ext.holm(group.raw_cluster_wild_p, family_size=2), group[adjusted], rtol=0, atol=1e-15
                )
                checks += 1
        self.assertEqual(checks, 12)


class BootstrapRobustnessTests(unittest.TestCase):
    def invoke(self, kind, data, rng, *, max_attempts=None, n_boot=1):
        if kind == "diversity":
            return main.bootstrap_site_profiles(data, "mt_l1_pooled", ["A", "B"], n_boot, rng,
                                                max_attempts=max_attempts)
        if kind == "paired":
            return main.paired_marker_turnover_bootstrap(data, ["A", "B"], ["C", "D"], n_boot, rng,
                                                        max_attempts=max_attempts)
        with patch.object(ext, "N_CLUSTER_BOOT", n_boot), patch.object(ext, "named_rng", return_value=rng):
            return ext.paired_cluster_bootstrap_adjusted_delta(
                data, "y_l1_pooled", ["A", "B"], ["C", "D"], zero_adjustments(), "test",
                max_attempts=max_attempts,
            )

    def test_missing_required_period_fails_before_rng_draw(self) -> None:
        data = synthetic_profiles()
        data = data[data.analysis_bin != main.BIN_LABELS[-1]]
        for kind in ["diversity", "paired", "adjusted"]:
            with self.subTest(kind=kind):
                rng = RejectingRng()
                with self.assertRaisesRegex(ValueError, "no contributing clusters.*B8"):
                    self.invoke(kind, data, rng)
                self.assertEqual(rng.calls, 0)

    def test_each_rejection_loop_raises_at_exact_limit(self) -> None:
        for kind in ["diversity", "paired", "adjusted"]:
            with self.subTest(kind=kind):
                rng = RejectingRng()
                with self.assertRaisesRegex(RuntimeError, r"accepted=0/1, attempted=2, max_attempts=2, rejected=2"):
                    self.invoke(kind, synthetic_profiles(), rng, max_attempts=2)
                self.assertEqual(rng.calls, 2)

    def test_successful_draws_and_rng_state_do_not_depend_on_unused_cap(self) -> None:
        for kind in ["diversity", "paired", "adjusted"]:
            with self.subTest(kind=kind):
                first_rng, second_rng = np.random.default_rng(17), np.random.default_rng(17)
                first = self.invoke(kind, synthetic_profiles(), first_rng, n_boot=8)
                second = self.invoke(kind, synthetic_profiles(), second_rng, n_boot=8, max_attempts=1_000)
                for a, b in zip(first, second):
                    if isinstance(a, pd.DataFrame):
                        pd.testing.assert_frame_equal(a, b, check_exact=True)
                    else:
                        self.assertEqual(a, b)
                self.assertEqual(first_rng.bit_generator.state, second_rng.bit_generator.state)

    def test_budget_is_total_across_replicates_and_never_returns_partial(self) -> None:
        budget = BootstrapAttemptBudget(3, context="example", max_attempts=2)
        budget.claim(0)
        budget.claim(1)
        with self.assertRaisesRegex(RuntimeError, r"accepted=2/3.*no partial"):
            budget.claim(2)

    def test_invalid_bootstrap_sizes_fail_explicitly(self) -> None:
        for size in [0, -1, 1.5, True]:
            with self.subTest(size=size), self.assertRaisesRegex(ValueError, "positive integer"):
                BootstrapAttemptBudget(size, context="example")
        for limit in [0, -1, 1.5, True]:
            with self.subTest(limit=limit), self.assertRaisesRegex(ValueError, "max_attempts"):
                BootstrapAttemptBudget(1, context="example", max_attempts=limit)


if __name__ == "__main__":
    unittest.main()

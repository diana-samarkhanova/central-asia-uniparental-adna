"""Regression tests for missing hypotheses and bounded statistical resampling."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
from statistical_utils import BootstrapAttemptBudget, holm_pvalues


class HolmRobustnessTests(unittest.TestCase):
    def test_missing_hypothesis_is_retained_in_default_family(self) -> None:
        np.testing.assert_allclose(
            holm_pvalues([0.01, np.nan, 0.30]), [0.03, np.nan, 0.60], equal_nan=True
        )

    def test_explicit_family_size_is_not_silently_shrunk(self) -> None:
        self.assertEqual(holm_pvalues([0.01], family_size=2).tolist(), [0.02])
        np.testing.assert_allclose(
            holm_pvalues([0.01, np.nan], family_size=2), [0.02, np.nan], equal_nan=True
        )
        np.testing.assert_allclose(
            holm_pvalues([0.01, np.nan, 0.30], family_size=2),
            [0.02, np.nan, 0.30], equal_nan=True,
        )

    def test_empty_and_all_missing_families_stay_missing(self) -> None:
        self.assertEqual(holm_pvalues([]).size, 0)
        self.assertTrue(np.isnan(holm_pvalues([np.nan, np.nan])).all())
        nullable = pd.Series([pd.NA, 0.01], dtype="Float64")
        np.testing.assert_allclose(holm_pvalues(nullable), [np.nan, 0.02], equal_nan=True)

    def test_invalid_p_values_and_family_sizes_fail(self) -> None:
        for value in [-0.001, 1.001, np.inf, -np.inf]:
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, "p values"):
                holm_pvalues([0.01, value])
        for size in [-1, 0, 1.5, True]:
            with self.subTest(size=size), self.assertRaisesRegex(ValueError, "family_size"):
                holm_pvalues([0.01], family_size=size)
        with self.assertRaisesRegex(ValueError, "one-dimensional"):
            holm_pvalues([[0.01], [0.02]])

    def test_ties_and_boundaries_obey_holm_step_down(self) -> None:
        np.testing.assert_allclose(
            holm_pvalues([1.0, 0.01, 0.01, 0.0, 0.40]), [1.0, 0.04, 0.04, 0.0, 0.80]
        )


class BootstrapBudgetTests(unittest.TestCase):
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

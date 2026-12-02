"""Boundary and interval checks shared with the R trajectory fixtures."""
import unittest

import numpy as np
from scipy.stats import t

from analysis.lineage_rules import (
    PERIOD_STARTS, classify_lineages, jackknife_interval, percentile_interval,
    period_for_year, r1ab_membership, site_ratio_interval,
)


class LineageRuleTests(unittest.TestCase):
    def test_calendar_edges_are_left_inclusive(self):
        for period, edge in enumerate(PERIOD_STARTS, 1):
            self.assertEqual(period_for_year(edge), period)
            self.assertEqual(period_for_year(edge - 0.5), period - 1 or None)
        self.assertEqual(period_for_year(1500), 8)
        self.assertIsNone(period_for_year(1500.5))

    def test_basal_y_and_marker_specific_resolution(self):
        self.assertEqual(classify_lineages("A", "A", "A1", "A1"), ("A", "", "A1", ""))
        self.assertEqual(classify_lineages("A", "A", "A1", "A1a"), ("A", "A", "A1", "A1a"))
        self.assertIsNone(r1ab_membership("R", "R1"))
        self.assertTrue(r1ab_membership("R", "R1b"))
        self.assertFalse(r1ab_membership("R", "R2"))

    def test_site_ratios_use_whole_clusters_and_linear_quantiles(self):
        np.testing.assert_allclose(percentile_interval([1, 2, 3, 4]), [1.075, 3.925])
        numerators, totals = [0, 1, 3], [1, 2, 3]
        weights = np.random.default_rng(7).multinomial(3, [1/3] * 3, size=512)
        direct = (weights @ numerators) / (weights @ totals)
        np.testing.assert_array_equal(
            site_ratio_interval(numerators, totals, 512, np.random.default_rng(7)),
            np.quantile(direct, [0.025, 0.975], method="linear"),
        )
        radius = t.ppf(0.975, 2) * np.sqrt(4 / 3)
        np.testing.assert_allclose(jackknife_interval(2, [1, 2, 3]), [2 - radius, 2 + radius])

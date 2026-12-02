import unittest

from analysis_extensions.planned_analysis.social.social import structure


class SiteOmissionTests(unittest.TestCase):
    def test_two_sites_and_one_stratum_give_a_point_but_no_omission_range(self):
        men = [
            dict(country="Kazakhstan", p=4, site=site, sex="M", m=mt, y=pat)
            for site, mt, pat in [
                ("A", "H", "Q"), ("A", "U", "Q"),
                ("B", "H", "R"), ("B", "U", "R"),
            ]
        ]
        summary, _, omissions = structure({"example": men}, baseline_only=True)
        estimate = next(row for row in summary
                        if row["window"] == "B4" and row["min_sites_per_cell"] == 2)
        self.assertEqual(estimate["delta_excess"], 1.5)
        self.assertEqual((estimate["leave1_low"], estimate["leave1_high"]), ("", ""))
        self.assertEqual(estimate["reason"], "no cell remains eligible after omitting a site")
        self.assertFalse(any(row["window"] == "B4" for row in omissions))

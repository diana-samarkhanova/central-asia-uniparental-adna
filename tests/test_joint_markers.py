"""Regression checks for common eligibility and blocked marker randomisation."""
import unittest

import numpy as np

from analysis_extensions.planned_analysis.joint.joint import cell_structure, select_cells, sign_test, structure_stats


def men():
    return [
        dict(id=str(i), sex="M", family=str(i), country="Kazakhstan", p=4, study="X",
             site=site, m=mt, y=y, ms=mt+"1", ys=y+"1b")
        for i, (site, mt, y) in enumerate([("a", "H", "Q"), ("a", "U", "Q"),
                                          ("b", "H", "R"), ("b", "U", "R")])
    ]


class JointMarkersTests(unittest.TestCase):
    def test_selection_recomputes_site_eligibility_after_depth_and_family_filters(self):
        people = men()
        people[0]["ys"] = ""
        people[0]["family"] = people[1]["family"]
        self.assertEqual(len(select_cells(people, {4}, "macro", "all_pairs")[1]), 1)
        for panel, kin in [("stem", "all_pairs"), ("macro", "one_per_documented_family")]:
            pairs, cells = select_cells(people, {4}, panel, kin)
            self.assertEqual((pairs, cells), (3, {}))

    def test_all_signs_enumerated_over_nonzero_sites(self):
        p, count, reason = sign_test([0, 1, 2], 100, np.random.default_rng(0))
        self.assertEqual((p, count, reason), (0.5, 4, ""))
        self.assertEqual(sign_test([0, 0], 100, np.random.default_rng(0))[0], "")

    def test_permutation_preserves_pairing_and_conditions_on_publication(self):
        people = men()
        cells = select_cells(people, {4}, "macro", "all_pairs")[1]
        out = structure_stats(cells, "macro_match", 99)
        self.assertEqual((out["mt_within"], out["mt_between"], out["y_within"], out["y_between"]),
                         (0, 0.5, 1, 0))
        self.assertEqual((out["estimate"], out["permutable_units"]), (1.5, 1))
        for person in people:
            person["study"] = person["site"]
        fixed = structure_stats(cells, "macro_match", 99)
        self.assertEqual((fixed["estimate"], fixed["permutable_units"], fixed["permutations"]), (1.5, 0, 0))
        self.assertNotIn("p_perm", fixed)
        # Perfectly linked marker labels must keep producing exactly equal sharing.
        records = tuple((r["site"], "one study", r["id"], r["m"], r["m"]) for r in people)
        values, null, movable = cell_structure(records, 99)
        np.testing.assert_array_equal(null, np.zeros(99))
        self.assertEqual((values[0], values[1], movable), (values[2], values[3], 1))

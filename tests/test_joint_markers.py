"""Regression checks for common eligibility and blocked marker randomisation."""
import unittest

import numpy as np

from analysis_extensions.planned_analysis.joint.joint import (
    cell_structure, plan_rows, select_cells, sign_test, structure_stats, window_change,
)


def men():
    return [
        dict(id=str(i), sex="M", family=str(i), country="Kazakhstan", p=4, study="X",
             site=site, m=mt, y=y, ms=mt+"1", ys=y+"1b")
        for i, (site, mt, y) in enumerate([("a", "H", "Q"), ("a", "U", "Q"),
                                          ("b", "H", "R"), ("b", "U", "R")])
    ]


class JointMarkersTests(unittest.TestCase):
    def test_plan_retains_singletons_for_h2_and_other_countries_for_h3(self):
        people = men()
        people.append(dict(people[0], id="single", site="c"))
        people.extend(dict(r, country="Uzbekistan", id="u" + r["id"]) for r in men())
        rows = plan_rows({"AADR": people}, draws=99)
        late = {r["definition"]: r for r in rows if r["window"] == "B4-8"}
        self.assertEqual(late["CDNOQ"]["paired_men"], 5)
        self.assertEqual(late["CDNO"]["paired_men"], 5)
        self.assertEqual((late["CDNOQ"]["y_hits"], late["CDNO"]["y_hits"]), (3, 0))
        self.assertEqual((late["macro_match"]["paired_men"], late["macro_match"]["cells"]), (8, 2))
        self.assertEqual(sum(bool(r["omitted_cell"]) for r in rows), 2)

    def test_same_site_has_the_same_weight_in_both_windows(self):
        early = {i: (i % 2, i + 1) for i in range(6)}
        late = {i: (2 * a, 2 * n) for i, (a, n) in early.items()}
        row = window_change(early, late, 199, np.random.default_rng(7))
        self.assertEqual((row["estimate"], row["ci_low"], row["ci_high"]), (0, 0, 0))
        self.assertEqual((row["shared_sites"], row["valid_draws"]), (6, 199))
        sparse = window_change({0: (1, 1)}, late, 199, np.random.default_rng(7))
        self.assertAlmostEqual(sparse["estimate"], 3 / 21 - 1)
        self.assertIn("ci_reason", sparse)
        self.assertNotIn("ci_low", sparse)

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

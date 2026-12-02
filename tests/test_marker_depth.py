"""Check the different Y denominators in the S6 resolution analysis."""

import unittest

from analysis_extensions.planned_analysis.autosomal.depth_sensitivity import (
    depth_by_study,
    frequencies,
    standardized_depth,
)


def record(identifier, macro, branch):
    row = dict(individual_id=identifier, study_key="source", publication="study",
               molecular_sex="M", mt_macro="H", mt_subclade="H2",
               y_macro=macro, y_subclade=branch)
    row["mt_stem"], row["y_stem"] = standardized_depth(row)
    return row


class MarkerDepthTests(unittest.TestCase):
    def test_denominator_depends_on_the_y_set(self):
        sample = [record(branch, macro, branch) for macro, branch in
                  (("R", "R"), ("R", "R1"), ("R", "R1a"), ("R", "R2"),
                   ("Q", "Q1b"), ("P", "P1"), ("Unresolved", "Unresolved"))]
        inventory, = depth_by_study(sample)
        self.assertEqual(inventory["y_named"], 6)
        original = frequencies(sample, "B4", "original")
        self.assertEqual((original["R1ab_n"], original["Y_total"]), (1, 3))
        self.assertEqual((original["paired_y_set_n"], original["paired_men"]), (1, 5))
        resolved = frequencies(sample, "B4", "explicit_stem")
        self.assertEqual((resolved["R1ab_n"], resolved["Y_total"], resolved["paired_men"]), (1, 2, 2))

    def test_conflicting_or_unresolved_labels_do_not_resolve_a_stem(self):
        row = record("sample", "Q", "R1b")
        self.assertEqual(row["y_stem"], "")
        row.update(mt_macro="Unresolved", mt_subclade="H2")
        row["mt_stem"], row["y_stem"] = standardized_depth(row)
        self.assertEqual(row["mt_stem"], "")
        original = frequencies([row], "B4", "original")
        self.assertEqual((original["mt_total"], original["paired_men"]), (0, 0))
        self.assertEqual(original["R1ab_n"], 0)

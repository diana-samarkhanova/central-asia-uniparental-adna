"""Check the site definitions and reference estimates used in Table S4."""
import csv
from pathlib import Path
import unittest

from analysis_extensions.planned_analysis.sensitivity.site_quality import (
    koktubek_sectors, recode, scenarios,
)

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "analysis_extensions/planned_analysis/sensitivity/quality_results"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


class TestSiteQuality(unittest.TestCase):
    def test_collection_field_overrides_short_site_name(self):
        people = [dict(id=x, site="Koktubek") for x in "abc"]
        rows = [dict(Poseidon_ID=x, Site="Koktubek", Collection_ID=label)
                for x, label in zip("abc", ("Koktobek II / K4", "Koktubek I", "Koktobek II/K3"))]
        mapping = koktubek_sectors(rows, people)
        self.assertEqual(mapping, {"a": "II", "b": "I", "c": "II"})
        with self.assertRaises(ValueError):
            koktubek_sectors(rows[:-1], people)
        with self.assertRaises(ValueError):
            koktubek_sectors(rows + rows[:1], people)
        rows[1]["Collection_ID"] = "Koktubek III"
        with self.assertRaises(ValueError):
            koktubek_sectors(rows, people)

    def test_recode_only_changes_additional_site_codes(self):
        rows = [dict(id="x", site="A"), dict(id="y", site="A"), dict(id="z", site="Koktubek")]
        split = recode(rows, {"y", "z"}, {"A"}, {"z": "II"})
        self.assertEqual([r["site"] for r in split], ["A", "A_Ghalichi", "Koktubek II"])
        self.assertEqual([r["site"] for r in rows], ["A", "A", "Koktubek"])
        self.assertEqual([r["id"] for r in split], [r["id"] for r in rows])

    def test_public_run_selects_primary_assessments(self):
        rows = [dict(id=x) for x in "abc"]
        runs = dict(scenarios({"AADR": rows}, {"c", "a"}, None))
        self.assertEqual(runs, {"baseline": {"AADR": rows},
                                "quality_pass": {"AADR": [rows[0], rows[2]]}})

    def test_baselines_match_table4(self):
        def key(r):
            return tuple(r[k] for k in ("cohort", "hypothesis", "window", "definition"))
        baseline = {key(r): r for r in read(DATA / "site_quality.csv") if r["scenario"] == "baseline"}
        for r in read(ROOT / "results/table4.csv"):
            if not r["estimate_pp"] or r["window"].startswith("post_"):
                continue
            with self.subTest(row=key(r)):
                original = baseline[key(r)]
                self.assertAlmostEqual(float(original["estimate_pp"]), float(r["estimate_pp"]), places=6)
                if r["p_perm"]:
                    self.assertAlmostEqual(float(original["p_perm"]), float(r["p_perm"]))
                if r["expected_exact_pp"]:
                    self.assertAlmostEqual(float(original["expected_h3_pp"]), float(r["expected_exact_pp"]), places=6)

    def test_relabeling_preserves_person_weighted_estimates(self):
        rows = read(DATA / "site_quality.csv")
        def key(r):
            return tuple(r[k] for k in ("cohort", "hypothesis", "window", "definition"))
        base = {key(r): r for r in rows if r["scenario"] == "baseline"}
        for r in rows:
            if not r["scenario"].startswith("split_") or r["hypothesis"] == "H3":
                continue
            with self.subTest(scenario=r["scenario"], row=key(r)):
                self.assertEqual(r["men"], base[key(r)]["men"])
                self.assertEqual(r["estimate_pp"], base[key(r)]["estimate_pp"])

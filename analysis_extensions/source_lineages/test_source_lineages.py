import csv
import hashlib
from pathlib import Path
import sys
import unittest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from build import mt_levels, outlier, y_levels
from build import ANALYSIS_SHA, SNAPSHOT_SHA, read_rows
from runtime import corrected_catalogue


class SourceLineageTests(unittest.TestCase):
    def test_basal_snp_labels(self):
        for call in ("A1", "A1-V161", "CT", "CT*", "CT-M168", "CF-P143", "IJK-M522", "K2-M526"):
            self.assertTrue(y_levels(call, "C2a1")[3], call)
            self.assertEqual(y_levels(call, "C2a1")[0], "Basal/unresolved")
        self.assertEqual(y_levels("C-M217", "C2a1a")[:2], ("C", "C2a"))
        self.assertEqual(y_levels("R-Z93", "")[:2], ("R", "R"))
        self.assertEqual(y_levels("R-M269", "Q1b")[:2], ("R", "R"))
        self.assertEqual(y_levels("", "C2a"), ("", "", "", False))
        self.assertEqual(y_levels("A1a", "A1a")[:2], ("A", "A1a"))
        self.assertEqual(mt_levels("A1a")[:2], ("A", "A1"))

    def test_source_qualifications(self):
        self.assertEqual(mt_levels("C4 (C4a1/C4b8/C4+152+16093)"), ("C", "C4", "C4"))
        self.assertEqual(mt_levels("U2e1'2'3"), ("U", "U2", "U2e1'2'3"))
        self.assertEqual(mt_levels("HV_CRS")[:2], ("HV", "HV"))
        self.assertEqual(mt_levels("H27+16093"), ("H", "H27", "H27"))
        self.assertEqual(mt_levels("U5b2b ")[:2], ("U", "U5"))
        self.assertEqual(mt_levels(".."), ("", "", ""))

    def test_outlier_boundaries(self):
        for g in ["group_o1", "group_o10.SG", "group_o.SG", "group-o", "group-O12-flag", "group_outlier"]:
            self.assertTrue(outlier(g), g)
        for g in ["Kyrgyzstan_Osh_IA", "group_old", "KZ_BAO20", "", None]:
            self.assertFalse(outlier(g), g)

    def test_frozen_output(self):
        snapshot = HERE/"results/source_lineages.csv"
        before = snapshot.read_bytes()
        analytical = corrected_catalogue(snapshot)
        self.assertIn(hashlib.sha256(before).hexdigest(), (SNAPSHOT_SHA, ANALYSIS_SHA))
        self.assertEqual(hashlib.sha256(analytical).hexdigest(), ANALYSIS_SHA)
        self.assertEqual(snapshot.read_bytes(), before)
        rows = read_rows(analytical)
        self.assertEqual(len({r["individual_id"] for r in rows}), 489)
        self.assertEqual(len({r["project_record_id"] for r in rows}), 489)
        self.assertEqual(sum(bool(r["mt_reported"]) for r in rows), 438)
        self.assertEqual(sum(bool(r["y_reported"]) for r in rows), 229)
        self.assertEqual(sum(bool(r["mt_reported"] and r["y_reported"]) for r in rows), 216)
        self.assertEqual(sum(r["population_outlier"]=="True" for r in rows), 27)
        self.assertEqual(sum(r["y_explicit_unresolved"]=="True" for r in rows), 10)
        aig = next(r for r in rows if r["individual_id"] == "AIG001")
        self.assertEqual((aig["y_reported"], aig["y_macro"]), ("A1", "Basal/unresolved"))
        boz = [r for r in rows if r["coordinate_status"] == "approximate_from_locality"]
        self.assertEqual(len(boz), 10)
        self.assertEqual({(r["site_key"], r["aadr_latitude_0_1deg"], r["aadr_longitude_0_1deg"],
                           r["latitude_0_1deg"], r["longitude_0_1deg"]) for r in boz},
                         {("SITE0103", "", "", "42.4", "76.2")})
        conflicting = [r for r in rows if r["coordinate_status"] == "conflicting_locality"]
        self.assertEqual([(r["individual_id"], r["aadr_latitude_0_1deg"], r["aadr_longitude_0_1deg"],
                           r["latitude_0_1deg"], r["longitude_0_1deg"]) for r in conflicting],
                         [("DA56", "43.1", "68.2", "", "")])
        self.assertEqual(sum(bool(r["mt_reported"]) and r["mt_call_genetic_id"]!=r["genetic_id"] for r in rows),9)
        self.assertEqual(sum(r["molecular_sex"]!="M" and bool(r["y_reported"]) for r in rows),0)

    def test_production_entry_points(self):
        sys.path.insert(0,str(HERE.parents[1]/"analysis"))
        import pandas as pd
        from run_analysis import major_haplogroup, population_outlier_labels, y_isogg_family_prefix

        self.assertEqual(major_haplogroup("CT-M168","Y"),"Basal/unresolved")
        self.assertEqual(y_isogg_family_prefix("CT-M168"),"Basal/unresolved")
        self.assertEqual(major_haplogroup("C-M217","Y"),"C")
        labels = ["Kyrgyzstan_Osh_IA","KZ_o1","KZ_o.SG","KZ-o1.AG"]
        self.assertEqual(list(population_outlier_labels(pd.Series(labels))),[False,True,True,True])

    def test_publication_mt_preserves_denominator(self):
        from publication_mt import summarize
        with (HERE/"results/source_lineages.csv").open(encoding="utf-8",newline="") as f:
            source = list(csv.DictReader(f))
        with (HERE/"results/mt_publication_crosswalk.csv").open(encoding="utf-8",newline="") as f:
            cross = list(csv.DictReader(f))
        self.assertEqual(len({r["project_record_id"] for r in cross}), 22)
        self.assertTrue(all(not r["mt_aadr_reported"] for r in cross))
        for r in cross:
            r["primary_sensitivity_eligible"] = r["primary_sensitivity_eligible"] == "True"
        result=summarize(source,cross)
        for scenario,count in [("frozen_aadr",438),("boz_article_qc",447),("boz_and_berel_qc",459),("all_22_reported",460)]:
            rows=[r for r in result if r["scenario"]==scenario]
            self.assertEqual(sum(r["n_people"] for r in rows),489)
            self.assertEqual(sum(r["n_mt_called"] for r in rows),count)

    def test_date_sensitivity_can_have_no_added_y_profile(self):
        from koken_sensitivity import compare
        with (HERE/"results/source_lineages.csv").open(encoding="utf-8",newline="") as f:
            source=list(csv.DictReader(f))
        with (HERE/"results/koken_macro_counts.csv").open(encoding="utf-8",newline="") as f:
            aggregate=list(csv.DictReader(f))
        for r in compare(source,aggregate):
            with self.subTest(scenario=r["scenario"],marker=r["marker"]):
                if r["scenario"]=="interval_within_B3" and r["marker"]=="Y":
                    self.assertEqual(r["added_calls"],0)
                    self.assertEqual(r["n_sites_frozen"],r["n_sites_expanded"])
                    self.assertEqual(float(r["tv_from_frozen"]),0)
                else:
                    self.assertEqual(r["n_sites_expanded"],r["n_sites_frozen"]+1)


if __name__=="__main__":
    unittest.main()

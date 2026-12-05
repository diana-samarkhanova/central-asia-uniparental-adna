"""Compare Table 4 with the public aggregate tables, including the additional series.

These checks do not reconstruct individual records. The optional private-data
run in planned_analysis/reproduce.py repeats the underlying calculations.
"""

import csv
from pathlib import Path
from statistics import mean
import unittest

ROOT = Path(__file__).resolve().parents[1]
PLAN = ROOT / "analysis_extensions/planned_analysis"
COHORTS = ("AADR", "external_only", "combined")
SLOPE = "post_900_BCE_per_1000_y"
ROWS = (
    ("H1", SLOPE, "MT8"), ("H1", "B4-B3", "MT8"),
    ("H2", "B4-8", "CDNOQ"), ("H2", "B4-8", "CDNO"), ("H2", "change", "CDNOQ"),
    ("H3", "all", "macro_match"), ("H3", "B1-3", "macro_match"), ("H3", "B4-8", "macro_match"),
)


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def key(row):
    return tuple(row[k] for k in ("hypothesis", "window", "definition", "cohort"))


class Table4(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.table = read_csv(ROOT / "results/table4.csv")
        cls.plan = {key(r): r for r in read_csv(PLAN / "joint/results/plan_tests.csv")
                    if r["kin"] == "all_pairs" and not r["omitted_cell"]}
        cls.cells = read_csv(PLAN / "h3_expectation/results/h3_cell_means.csv")
        cls.null = {(r["cohort"], r["window"]): r for r in
                    read_csv(PLAN / "h3_expectation/results/h3_null_means.csv") if not r["omitted_cell"]}

    def number(self, value, target, factor=1):
        if target == "":
            self.assertEqual(value, "")
        else:
            self.assertAlmostEqual(float(value), factor * float(target), delta=1e-9)

    def test_coverage(self):
        self.assertCountEqual([key(r) for r in self.table], [(*r, c) for r in ROWS for c in COHORTS])

    def test_values(self):
        for row in self.table:
            h, window, definition, cohort = key(row)
            with self.subTest(comparison=key(row)):
                if h != "H3":
                    self.assertEqual((row["expected_exact_pp"], row["expected_mc_pp"]), ("", ""))
                if window == SLOPE:
                    self.check_slope(row)
                    continue

                ref = self.plan[key(row)]
                self.number(row["estimate_pp"], ref["estimate"], 100)
                self.number(row["p_perm"], ref["p_perm"])
                # Table 4 reports permutation expectations rather than intervals for H3.
                for field in ("ci_low", "ci_high"):
                    self.number(row[field + "_pp"], "" if h == "H3" else ref[field], 100)

                if h == "H3":
                    self.check_matches(row, ref)
                elif h == "H1" or window == "change":
                    n1, n2 = int(ref["early_n"]), int(ref["late_n"])
                    k1, k2 = int(ref["early_sum"]), int(ref["late_sum"])
                    self.number(row["estimate_pp"], k2 / n2 - k1 / n1, 100)
                    if h == "H1":
                        sample = f"B3 {k1}/{n1}, B4 {k2}/{n2}"
                    else:
                        sample = f"B1-3 {n1} men, B4-8 {n2} men"
                    self.assertEqual(row["sample"], sample)
                else:
                    n = int(ref["paired_men"])
                    y, mt = int(ref["y_hits"]), int(ref["mt_hits"])
                    self.assertEqual(row["sample"], f"Y {y}/{n}, mtDNA {mt}/{n}")
                    self.number(row["estimate_pp"], (y - mt) / n, 100)

    def check_slope(self, row):
        self.assertEqual(row["p_perm"], "")
        if row["cohort"] != "AADR":
            for field in ("sample", "estimate_pp", "ci_low_pp", "ci_high_pp"):
                self.assertEqual(row[field], "")
            return
        models = read_csv(PLAN / "trend/results/trend_linear_probability.csv")
        spec = ("population", "set", "form", "knot", "segment")
        model, = [r for r in models if tuple(r[k] for k in spec) == ("KZ_KG", "mt8", "piecewise", "-900", "after")]
        self.assertEqual(row["sample"], f"{model['n']} people, {model['sites']} sites")
        self.number(row["estimate_pp"], model["slope_pp_per_millennium"])
        self.number(row["ci_low_pp"], model["low_pp"])
        self.number(row["ci_high_pp"], model["high_pp"])

    def check_matches(self, row, ref):
        cohort, window = row["cohort"], row["window"]
        null = self.null[cohort, window]
        for name in ("expected_exact_pp", "expected_mc_pp", "p_perm"):
            self.number(row[name], null[name])
        self.number(row["estimate_pp"], null["observed_pp"])
        periods = {"all": range(1, 9), "B1-3": range(1, 4), "B4-8": range(4, 9)}[window]
        cells = [r for r in self.cells if r["cohort"] == cohort and int(r["period"][1:]) in periods]
        men = sum(int(r["men"]) for r in cells)
        self.assertEqual((men, len(cells)), (int(ref["paired_men"]), int(ref["cells"])))
        self.assertEqual(row["sample"], f"{men} men, {len(cells)} cell" + ("s" if len(cells) != 1 else ""))
        if cells:
            for source, target in (("observed_pp", "estimate_pp"), ("expected_exact_pp", "expected_exact_pp"),
                                   ("expected_mc_pp", "expected_mc_pp")):
                self.number(row[target], mean(float(r[source]) for r in cells))


if __name__ == "__main__":
    unittest.main()

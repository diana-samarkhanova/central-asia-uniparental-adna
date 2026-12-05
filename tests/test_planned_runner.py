"""Check the public and supplementary paths through the H1–H3 runner."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from analysis_extensions.planned_analysis import reproduce as runner


class PlannedRunnerTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.reference = self.root / "reference"
        self.output = self.root / "output"
        self.reference.mkdir()
        self.output.mkdir()

    def test_source_paths_follow_the_input_directory(self):
        keys = set(runner.SOCIAL_KEYS + runner.COHORT_KEYS)
        paths = {key: f"{key}.csv" for key in keys if key != "extra"}
        for filename in paths.values():
            (self.root / filename).touch()
        paths["extra"] = "additional"
        additional = self.root / paths["extra"]
        additional.mkdir()
        for name in ("additional_site_counts", "additional_marker_records", "berel_published_updates"):
            (additional / (name + ".csv")).touch()
        (self.root / "sources.json").write_text(json.dumps(paths), encoding="utf-8")
        resolved = runner.read_source_paths(self.root)
        self.assertEqual(resolved["extra"], additional.resolve())
        self.assertEqual(resolved["aadr"], (self.root / paths["aadr"]).resolve())
        (additional / "additional_marker_records.csv").unlink()
        with self.assertRaisesRegex(ValueError, "additional_marker_records"):
            runner.read_source_paths(self.root)

    def test_public_h3_subset_does_not_satisfy_the_full_comparison(self):
        header = "cohort,window,expected_exact_pp\n"
        public = header + "AADR,all,-2.1\n"
        full = public + "combined,all,-1.3\n"
        (self.reference / "h3.csv").write_text(full, encoding="utf-8")
        observed = self.output / "h3.csv"
        observed.write_text(public, encoding="utf-8")
        result = runner.compare_tables(self.reference, self.output, social_baseline=True)
        self.assertEqual(result[0]["rows"], 1)
        with self.assertRaisesRegex(ValueError, "Aggregate comparison failed"):
            runner.compare_tables(self.reference, self.output)
        observed.write_text(full, encoding="utf-8")
        self.assertEqual(runner.compare_tables(self.reference, self.output)[0]["rows"], 2)

    def test_only_explicitly_skipped_tables_may_be_missing(self):
        data = "period,n\nB4,10\n"
        for name in ("time.csv", "site_codes.csv"):
            (self.reference / name).write_text(data, encoding="utf-8")
        (self.output / "time.csv").write_text(data, encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "CSV inventory"):
            runner.compare_tables(self.reference, self.output)
        report = runner.compare_tables(self.reference, self.output, skip={"site_codes.csv"})
        self.assertEqual([entry["file"] for entry in report], ["time.csv"])
        (self.output / "time.csv").write_text("period,n\nB4,11\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Aggregate comparison failed"):
            runner.compare_tables(self.reference, self.output, skip={"site_codes.csv"})


if __name__ == "__main__":
    unittest.main()

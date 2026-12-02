"""Guards against false reproduction claims and accidental release overwrite."""
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / "analysis/reproduce.py"
SPEC = importlib.util.spec_from_file_location("reproduce", SCRIPT)
reproduce = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(reproduce)


class ReproductionRunnerTests(unittest.TestCase):
    def test_review_revision_is_explicitly_selected(self):
        defaults = reproduce.parse_args(["--mode", "derived", "--output", "/tmp/adna-run"])
        self.assertFalse(defaults.include_review_revision)
        selected = reproduce.parse_args([
            "--mode", "derived", "--output", "/tmp/adna-run", "--include-review-revision"
        ])
        self.assertTrue(selected.include_review_revision)

    def test_changed_input_is_rejected_before_statistical_run(self):
        with tempfile.TemporaryDirectory() as folder:
            changed = Path(folder) / "input.csv"
            changed.write_text("latitude_0_1deg\n0.0\n")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                reproduce.verify_analytical_input(changed)
        self.assertEqual(reproduce.verify_analytical_input(reproduce.PUBLIC_INPUT),
                         reproduce.FROZEN_INPUT_SHA256)

    def test_cannot_write_inside_release_or_existing_results(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder) / "repo"
            root.mkdir()
            with self.assertRaises(ValueError):
                reproduce.reserve_output(root / "results", root)
            external = Path(folder) / "external"
            external.mkdir()
            with self.assertRaises(ValueError):
                reproduce.reserve_output(external / ".." / "repo" / "results", root)
            self.assertFalse((root / "results").exists())
            old = Path(folder) / "old"
            old.mkdir()
            (old / "important.txt").write_text("preserve")
            with self.assertRaises(ValueError):
                reproduce.reserve_output(old, root)
            self.assertEqual((old / "important.txt").read_text(), "preserve")

    def test_compare_requires_files_and_matching_schema(self):
        with tempfile.TemporaryDirectory() as folder:
            a, b = Path(folder) / "a.csv", Path(folder) / "b.csv"
            a.write_text("marker,estimate\nmtDNA,0.5\n")
            self.assertEqual(reproduce.compare_csv(a, b)["status"], "missing")
            b.write_text("marker,value\nmtDNA,0.5\n")
            self.assertEqual(reproduce.compare_csv(a, b)["status"], "schema_mismatch")

    def test_malformed_csv_records_cannot_match(self):
        tables = [
            ("mean,weight\n0.1,0.2\n", "mean,weight\n999,0.1,0.2\n"),
            ("marker,estimate\nA,\nB,0.2\n", "marker,estimate\nA\nB,0.2\n"),
            ("marker,value,value.1\nA,0.1,0.9\n", "marker,value,value\nA,0.1,0.9\n"),
        ]
        with tempfile.TemporaryDirectory() as folder:
            expected, observed = Path(folder) / "expected.csv", Path(folder) / "observed.csv"
            for reference, malformed in tables:
                with self.subTest(malformed=malformed):
                    expected.write_text(reference)
                    observed.write_text(malformed)
                    self.assertEqual(reproduce.compare_csv(expected, observed)["status"], "schema_mismatch")

    def test_incomplete_source_supplement_rejected_before_creating_results(self):
        runner = SCRIPT.parents[1] / "analysis_extensions/planned_analysis/reproduce.py"
        with tempfile.TemporaryDirectory() as folder:
            source = Path(folder)
            output = source / "results"
            (source / "source.csv").touch()
            (source / "extra").mkdir()
            complete = dict.fromkeys(
                "catalogue janno kin_edges status aadr historical_package ghalichi berel ulitau birlik_overlaps".split(),
                "source.csv",
            )
            cases = [({"catalogue": "source.csv"}, "Missing source keys"),
                     ({**complete, "extra": "extra"}, "additional_site_counts.csv")]
            for config, message in cases:
                with self.subTest(message=message):
                    (source / "sources.json").write_text(json.dumps(config))
                    process = subprocess.run(
                        [sys.executable, "-B", str(runner), "--private-data-dir", str(source),
                         "--output", str(output), "--rscript", str(source / "unused_Rscript")],
                        capture_output=True, text=True,
                    )
                    self.assertEqual(process.returncode, 2, process.stderr)
                    self.assertIn(message, process.stderr)
                    self.assertFalse(output.exists())

    def test_roundoff_allowed_but_scientific_or_label_changes_fail(self):
        with tempfile.TemporaryDirectory() as folder:
            a, b = Path(folder) / "a.csv", Path(folder) / "b.csv"
            a.write_text("marker,estimate\nmtDNA,0.5\n")
            b.write_text("marker,estimate\nmtDNA,0.500000000000001\n")
            self.assertEqual(reproduce.compare_csv(a, b)["status"], "match")
            b.write_text("marker,estimate\nmtDNA,0.6\n")
            self.assertEqual(reproduce.compare_csv(a, b)["status"], "different")
            b.write_text("marker,estimate\nY,0.5\n")
            self.assertEqual(reproduce.compare_csv(a, b)["different_columns"], ["marker"])

    def test_empty_and_nonfinite_values_do_not_mask_difference(self):
        with tempfile.TemporaryDirectory() as folder:
            a, b = Path(folder) / "a.csv", Path(folder) / "b.csv"
            a.write_text("marker,estimate\nmtDNA,\nY,inf\n")
            b.write_text("marker,estimate\nmtDNA,\nY,inf\n")
            self.assertEqual(reproduce.compare_csv(a, b)["status"], "match")
            b.write_text("marker,estimate\nmtDNA,0\nY,inf\n")
            self.assertEqual(reproduce.compare_csv(a, b)["status"], "different")

    def test_large_calibration_seed_is_compared_exactly(self):
        with tempfile.TemporaryDirectory() as folder:
            a, b = Path(folder) / "a.csv", Path(folder) / "b.csv"
            a.write_text("inner_seed,p_value\n18446744073709551614,0.04\n")
            b.write_text("inner_seed,p_value\n18446744073709551615,0.04\n")
            self.assertEqual(reproduce.compare_csv(a, b)["different_columns"], ["inner_seed"])


if __name__ == "__main__":
    unittest.main()

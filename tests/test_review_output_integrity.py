"""Guard the review-output verifier against false acceptance of changed results."""
import importlib.util
from pathlib import Path
import tempfile
import unittest
import sys

import numpy as np
import pandas as pd

SCRIPT = Path(__file__).resolve().parents[1] / "analysis/test_review_revision_outputs.py"
SPEC = importlib.util.spec_from_file_location("review_output_checks", SCRIPT)
checks = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(checks)
sys.path.insert(0, str(SCRIPT.parent))
import verify_release


class ReviewOutputIntegrityTests(unittest.TestCase):
    def test_only_exact_approved_statistical_figure_pdf_paths_are_allowed(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            approved = root / sorted(verify_release.APPROVED_STATISTICAL_FIGURE_PDFS)[0]
            approved.parent.mkdir(parents=True)
            approved.write_bytes(b"%PDF-1.4\nverified plotting fixture\n%%EOF\n")
            approved.with_suffix(".png").write_bytes(b"\x89PNG\r\n\x1a\n")
            failures = []
            verify_release.verify_forbidden_files(root, failures)
            self.assertEqual(failures, [])
            unrelated = root / "manuscript.pdf"
            unrelated.write_bytes(approved.read_bytes())
            failures = []
            verify_release.verify_forbidden_files(root, failures)
            self.assertTrue(any("manuscript.pdf" in item for item in failures))
            approved.write_text("This is not a PDF")
            failures = []
            verify_release.verify_forbidden_files(root, failures)
            self.assertTrue(any("invalid PDF signature" in item for item in failures))

    def test_missing_hypothesis_keeps_declared_family_and_missing_output(self):
        frame = pd.DataFrame({"scenario": ["a", "a"], "marker": ["mtDNA", "Y"],
                              "raw_cluster_wild_p": [.04, np.nan],
                              "holm_two_marker_p": [.08, np.nan], "holm_family_size": [2, 2]})
        checks.check_marker_families(frame, ["scenario"])
        frame.loc[0, "holm_two_marker_p"] = .04
        with self.assertRaises(AssertionError):
            checks.check_marker_families(frame, ["scenario"])
        frame.loc[0, "holm_two_marker_p"] = .08
        frame.loc[1, "holm_two_marker_p"] = .08
        with self.assertRaises(AssertionError):
            checks.check_marker_families(frame, ["scenario"])

    def test_removed_marker_hypothesis_is_not_silently_accepted(self):
        frame = pd.DataFrame({"scenario": ["a"], "marker": ["Y"],
                              "raw_cluster_wild_p": [.04], "holm_two_marker_p": [.08],
                              "holm_family_size": [2]})
        with self.assertRaises(AssertionError):
            checks.check_marker_families(frame, ["scenario"])

    def test_hash_verification_rejects_modified_missing_and_external_outputs(self):
        with tempfile.TemporaryDirectory() as folder:
            directory = Path(folder) / "results"
            directory.mkdir()
            table = directory / "table.csv"
            table.write_text("rate\n0.05\n")
            hashes = {"table.csv": checks.sha256(table)}
            checks.check_output_hashes(directory, hashes, {"table.csv"})
            table.write_text("rate\n0.01\n")
            with self.assertRaises(AssertionError):
                checks.check_output_hashes(directory, hashes, {"table.csv"})
            with self.assertRaises(AssertionError):
                checks.check_output_hashes(directory, {}, {"table.csv"})
            outside = directory.parent / "outside.csv"
            outside.write_text("rate\n0.05\n")
            with self.assertRaises(AssertionError):
                checks.check_output_hashes(directory, {"../outside.csv": checks.sha256(outside)}, set())


if __name__ == "__main__":
    unittest.main()

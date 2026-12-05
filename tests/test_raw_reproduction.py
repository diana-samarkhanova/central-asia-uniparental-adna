"""Regression checks for independent raw-source reproduction."""

from __future__ import annotations

import os
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))

from run_analysis import frozen_catalogue_order, sha256
from catalogue_counts import EXPECTED
from extract_aadr_input import (  # noqa: E402
    EXPECTED_OUTPUT_SHA256,
    extract_aadr_input,
)


class RawReproductionTests(unittest.TestCase):
    def test_extractor_preserves_sources_existing_outputs_and_work(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "source.anno"
            source.write_text("preserve source")
            with self.assertRaisesRegex(ValueError, "new file"):
                extract_aadr_input(source, root / "new-work", source)
            output = root / "output.csv"
            output.write_text("preserve output")
            with self.assertRaisesRegex(ValueError, "new file"):
                extract_aadr_input(source, root / "new-work", output)
            work = root / "old-work"
            work.mkdir()
            (work / "important.txt").write_text("preserve work")
            with self.assertRaisesRegex(ValueError, "absent or empty"):
                extract_aadr_input(source, work, root / "new-output.csv")
            self.assertEqual(source.read_text(), "preserve source")
            self.assertEqual(output.read_text(), "preserve output")
            self.assertEqual((work / "important.txt").read_text(), "preserve work")

    def test_extractor_rejects_changed_source_before_creating_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "incorrect_aadr.anno"
            source.write_text("changed source\n", encoding="utf-8")
            work = root / "work"
            output = root / "result.csv"
            with self.assertRaisesRegex(ValueError, "AADR SHA-256 mismatch"):
                extract_aadr_input(source, work, output)
            self.assertFalse(work.exists())
            self.assertFalse(output.exists())

    @unittest.skipUnless(
        os.environ.get("ADNA_AADR_FIXTURE"),
        "Set ADNA_AADR_FIXTURE to the original AADR v66.p1 annotation",
    )
    def test_aadr_rebuilds_exact_released_input(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            output = root / "input.csv"
            report = extract_aadr_input(
                Path(os.environ["ADNA_AADR_FIXTURE"]), root / "work", output
            )
            self.assertEqual(sha256(output), EXPECTED_OUTPUT_SHA256)
            self.assertEqual(
                tuple(report[key] for key in ("primary_records", "primary_sites", "mt_calls", "y_calls")),
                tuple(EXPECTED[k] for k in ("n_individuals", "n_sites", "mt_called", "y_called")),
            )
            self.assertTrue(report["matches_frozen_input_byte_for_byte"])
            self.assertFalse(report["cross_database_audits_recomputed"])

    def test_country_date_ties_have_deterministic_record_order(self) -> None:
        source = pd.DataFrame(
            {
                "individual_id": ["example_c", "example_b", "example_d", "example_a"],
                "country": ["Uzbekistan", "Kazakhstan", "Kazakhstan", "Kazakhstan"],
                "date_bp": [6000, 4000, 3000, 4000],
            }
        )
        expected = ["example_a", "example_b", "example_d", "example_c"]
        self.assertEqual(frozen_catalogue_order(source).individual_id.tolist(), expected)
        self.assertEqual(
            frozen_catalogue_order(source.iloc[::-1]).individual_id.tolist(), expected
        )
        self.assertEqual(source.individual_id.iloc[0], "example_c")


if __name__ == "__main__":
    unittest.main()

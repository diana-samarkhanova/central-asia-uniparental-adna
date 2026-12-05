"""Reference totals for the published AADR input, before adding other studies."""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "analysis_extensions/source_lineages/results/source_manifest.json"
_metadata = json.loads(SOURCE.read_text(encoding="utf-8"))
EXPECTED = {key: _metadata[key] for key in ("n_individuals", "n_sites", "mt_called", "y_called")}


def check_counts(**observed):
    """Compare observed counts to the AADR reference without filtering records."""
    for key, value in observed.items():
        if value != EXPECTED[key]:
            raise ValueError(f"AADR {key}: observed {value}, expected {EXPECTED[key]}")

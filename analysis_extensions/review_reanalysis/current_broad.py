"""Recompute the broad-category models with the source catalogue's basal Y calls."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "results/review-reanalysis/specifications"))
from run_specs import compute_grid, load_catalogue
sys.path.insert(0, str(ROOT / "analysis"))
from reproduce import compare_csv
import pandas as pd


def current_catalogue():
    historical = load_catalogue()
    source = pd.read_csv(ROOT / "analysis_extensions/source_lineages/results/source_lineages.csv",
                         dtype=str, keep_default_na=False).set_index("project_record_id")
    ids = historical.project_record_id
    if not source.index.is_unique or set(ids) != set(source.index):
        raise ValueError("Historical and source-resolved catalogues have different people.")
    rows = source.loc[ids].reset_index(drop=True)
    basal = rows.y_macro.eq("Basal/unresolved")
    historical.loc[basal, "y_category"] = "Basal/unresolved"
    historical.loc[basal, "y_prefix_category"] = "Basal/unresolved"
    return historical


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--check", action="store_true", help="Compare every CSV with its reference")
    args = parser.parse_args()
    out = args.output.resolve()
    if out.exists() or out.is_relative_to(ROOT):
        parser.error("Choose a new output directory outside the checkout.")
    out.mkdir(parents=True)
    data = current_catalogue()
    grid = compute_grid(data, 9999)
    grid.to_csv(out / "specification_grid.csv", index=False, float_format="%.12g")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    with TemporaryDirectory() as tmp:
        coded = Path(tmp) / "broad_categories.csv"
        data.to_csv(coded, index=False)
        for script in ("site_turnover.py", "neutral_continuity.py"):
            subprocess.run([sys.executable, "-B", HERE / script, "--input", coded, "--out", out],
                           cwd=ROOT, check=True, env=env)
    if args.check:
        references = HERE / "current_results"
        files = sorted(out.glob("*.csv"))
        if {p.name for p in files} != {p.name for p in references.glob("*.csv")}:
            raise ValueError("Current broad-category CSV inventory differs.")
        for result in files:
            comparison = compare_csv(references / result.name, result)
            if comparison["status"] != "match":
                raise ValueError(f"{result.name}: {comparison}")
        print(f"Matched {len(files)} broad-category tables.")


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "analysis_extensions/source_lineages"))
    from runtime import run_analysis
    run_analysis(main, __file__)

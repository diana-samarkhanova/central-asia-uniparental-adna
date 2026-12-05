"""Reproduce the paper in a new directory outside this checkout."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--private-data-dir", type=Path, help="Local project or its data directory with sources.json")
    parser.add_argument("--s4", type=Path, help="Original Gnecchi-Ruscone et al. (2021) Data file S4")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--include-background", action="store_true",
                        help="Also rerun the category grid, trajectories, power and sampling analyses")
    args = parser.parse_args()
    out = args.output.resolve()
    if out.exists() or out.is_relative_to(ROOT):
        parser.error("Use a new directory outside the repository.")
    r = shutil.which(args.rscript)
    if not r:
        parser.error("Rscript is not on PATH. Supply its location with --rscript.")
    private, models = [], []
    if args.private_data_dir:
        project = args.private_data_dir.resolve()
        if (project / "sources.json").is_file():
            project = project.parent
        if not (project / "data/sources.json").is_file():
            parser.error("Expected data/sources.json in the supplied project.")
        if project.is_relative_to(ROOT):
            parser.error("Keep individual source files outside the public checkout.")
        private = ["--private-data-dir", project]
    if args.s4:
        if not args.s4.is_file():
            parser.error("Cannot find Data file S4.")
        models = ["--s4", args.s4.resolve()]
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg", PYTHONUTF8="1")

    def run(script, *flags):
        print(f"Running {script}", flush=True)
        subprocess.run([sys.executable, "-B", script, *flags], check=True, cwd=ROOT, env=env)

    run("analysis/verify_release.py")
    out.mkdir(parents=True)
    run("analysis_extensions/planned_analysis/reproduce.py", "--output", out / "hypotheses",
        "--rscript", r, *private, *models)
    run("figures/reproduce.py", "--output", out / "figures", "--rscript", r, *private)
    grid = []
    if args.include_background:
        run("analysis_extensions/review_reanalysis/current_broad.py", "--output", out / "composition", "--check")
        run("analysis/reproduce_lineage_review.py", "--output", out / "background", "--rscript", r)
        grid = ["--grid", out / "composition/specification_grid.csv"]
    run("analysis/article_tables.py", "--output", out / "tables", *grid)
    sys.dont_write_bytecode = True
    from analysis.reproduce import compare_csv
    for name in ("table1.csv", "table2.csv", "table3.csv"):
        comparison = compare_csv(ROOT / "results" / name, out / "tables" / name)
        if comparison["status"] != "match":
            raise SystemExit(f"{name} differs from the article reference: {comparison}")
    run("-m", "unittest", "discover", "-s", "tests", "-p", "test_table4.py")
    print("Table 4 is checked against its component tables. See results/table4.csv.")
    if not private:
        print("Additional publication records were not refitted. See hypotheses/comparison.json.")
    if not models:
        print("External qpAdm workbook not supplied. Its model ranges were not re-extracted.")


if __name__ == "__main__":
    main()

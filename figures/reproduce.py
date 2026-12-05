"""Rebuild the manuscript figures and additional checks from the public repository."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
REFERENCE = HERE / "results"
SOURCE = ROOT / "analysis_extensions/source_lineages/results/source_lineages.csv"
REVIEW = ROOT / "results/review-reanalysis"
CURRENT_MODELS = ROOT / "analysis_extensions/review_reanalysis/current_results"


def map_digest(path):
    """Hash the sorted, rounded map records independently of OS and CSV quoting."""
    import csv
    import hashlib
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        points = sorted((r["b"], round(float(r["latitude_0_1deg"]), 5),
                         round(float(r["longitude_0_1deg"]), 5), r["coordinate_status"],
                         int(r["individuals"])) for r in reader)
    return hashlib.sha256(json.dumps(points, separators=(",", ":")).encode()).hexdigest()


def prepare_figures(output):
    """Collect the public inputs in a relocatable RStudio project."""
    data = output / "data"
    data.mkdir()
    scripts = output / "R"
    scripts.mkdir()
    shutil.copyfile(HERE / "make_figures.R", output / "make_figures.R")
    shutil.copyfile(HERE / "figure_legends_EN.txt", output / "figure_legends_EN.txt")
    shutil.copyfile(HERE / "Central_Asia_Figures.Rproj", output / "Central_Asia_Figures.Rproj")
    shutil.copyfile(ROOT / "analysis_extensions/review_trajectories/review.R", scripts / "review.R")
    for filename in ("lineage_rules.R", "lineage_rules.tsv"):
        shutil.copyfile(ROOT / "analysis" / filename, scripts / filename)
    for source in (
        HERE / "ne110m_borders.csv",
        ROOT / "data/derived/central_asia_analysis_input_v1.csv",
        SOURCE,
        REVIEW / "trajectories/named_lineage_frequencies.csv",
        REVIEW / "trajectories/period_frequencies.csv",
        REVIEW / "trajectories/paired_male_contrasts.csv",
        ROOT / "analysis_extensions/planned_analysis/joint/results/plan_tests.csv",
        CURRENT_MODELS / "adjacent_nulls.csv",
        CURRENT_MODELS / "standardized_diversity.csv",
        CURRENT_MODELS / "specification_grid.csv",
    ):
        shutil.copyfile(source, data / source.name)


def check_json(expected, actual):
    if isinstance(expected, dict):
        return isinstance(actual, dict) and expected.keys() == actual.keys() and all(
            check_json(value, actual[key]) for key, value in expected.items()
        )
    if isinstance(expected, list):
        return isinstance(actual, list) and len(expected) == len(actual) and all(
            check_json(left, right) for left, right in zip(expected, actual)
        )
    if isinstance(expected, float):
        return isinstance(actual, (int, float)) and math.isclose(expected, actual, rel_tol=1e-9, abs_tol=1e-12)
    return expected == actual


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="An unused directory outside the checkout")
    parser.add_argument("--rscript", default="Rscript")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--private-data-dir", type=Path,
                      help="Local project containing data/additional for the three expanded cohort tables")
    mode.add_argument("--expanded-inputs", type=Path,
                      help="Alternatively, pass the directory with the two additional CSVs directly")
    mode.add_argument("--plots-only", action="store_true",
                      help="Render the five plots and compare their source tables without other analyses")
    parser.add_argument("--legacy-figure-4", action="store_true",
                        help="Also write Figure S2 under its former filenames, fig04.pdf and fig04.png.")
    args = parser.parse_args()
    if args.private_data_dir:
        args.expanded_inputs = args.private_data_dir / "data/additional"
    if args.expanded_inputs:
        for name in ("additional_site_counts.csv", "berel_published_updates.csv"):
            if not (args.expanded_inputs / name).is_file():
                parser.error(f"Missing local input {name}. See figures/expanded/README.md.")
    output = args.output.resolve()
    if output.is_relative_to(ROOT) or output.exists():
        parser.error("Choose a new output directory outside the checkout.")
    output.mkdir(parents=True)
    prepare_figures(output)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               OMP_NUM_THREADS="1", PYTHONUTF8="1")
    subprocess.run([args.rscript, "--vanilla", "make_figures.R"], cwd=output, env=env, check=True)
    sys.path.insert(0, str(ROOT / "analysis"))
    from reproduce import compare_csv

    def compare(name, directory):
        if name == "mapped_site_period_coordinates.csv":
            if map_digest(directory / name) != (REFERENCE / "map.sha256").read_text().strip():
                raise ValueError("Mapped site-period counts, coordinates or location flags differ")
            return
        comparison = compare_csv(REFERENCE / name, directory / name)
        if comparison["status"] != "match":
            raise ValueError(f"{name} differs from its reference: {comparison}")

    plot_tables = {"figS1_df_benchmark.csv", "lineage_estimates_and_intervals.csv",
                   "mapped_site_period_coordinates.csv", "fig02_paired_contrasts.csv"}
    for name in sorted(plot_tables):
        compare(name, output / "tables")
    for fig in ("fig01", "fig02", "fig03", "figS1", "figS2"):
        for suffix in (".pdf", ".png", ".tif"):
            if not (output / "figures" / (fig + suffix)).is_file():
                raise ValueError(f"Missing output: {fig}{suffix}")
    if args.legacy_figure_4:
        figures = output / "figures"
        for extension in ("pdf", "png"):
            shutil.copyfile(figures / f"figS2.{extension}", figures / f"fig04.{extension}")
    print(f"Compared four plotting tables and wrote five figures to {output}")
    if args.plots_only:
        return

    results = output / "checks"
    results.mkdir()
    subprocess.run([sys.executable, HERE / "extra_sensitivity.py", "--repo", ROOT, "--out", results],
                   env=env, check=True)
    subprocess.run([args.rscript, HERE / "temporal_shape.R", "--repo", ROOT, "--out", results],
                   env=env, check=True)
    if args.expanded_inputs:
        subprocess.run([sys.executable, HERE / "expanded/expanded_cohort.py", "--repo", ROOT,
                        "--data", args.expanded_inputs, "--out", results], env=env, check=True)
    else:
        print("Skipped the three additional cohort tables. Use --private-data-dir for these comparisons.")
    for script, args_, filename in (
        ("calendar_check.py", [SOURCE], "calendar.txt"),
        ("raw_proportions.py", [], "raw_proportions.txt"),
        ("dispersion.py", [], "dispersion.json"),
    ):
        with (results / filename).open("wb") as handle:
            subprocess.run([sys.executable, HERE / script, *args_], env=env, check=True, stdout=handle)
    expanded = {"cohort_sizes.csv", "mt_fractions.csv", "paired_contrasts.csv"}
    for path in sorted(REFERENCE.glob("*.csv")):
        if path.name in plot_tables or (path.name in expanded and not args.expanded_inputs):
            continue
        compare(path.name, results)
    for name in ("calendar.txt", "raw_proportions.txt"):
        if (REFERENCE / name).read_text(encoding="utf-8") != (results / name).read_text(encoding="utf-8"):
            raise ValueError(f"{name} differs from its reference")
    read_json = lambda path: json.loads(path.read_text(encoding="utf-8"))
    if not check_json(read_json(REFERENCE / "dispersion.json"), read_json(results / "dispersion.json")):
        raise ValueError("Dispersion diagnostics differ from their reference")
    print(f"Compared date checks and sensitivity analyses in {results}")


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "analysis_extensions/source_lineages"))
    from runtime import run_analysis
    run_analysis(main, __file__)

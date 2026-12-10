"""Recalculate H1–H3 and the subsequent checks on time, location and site coding."""
import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "analysis"))
from reproduce import compare_csv

SOCIAL_KEYS = ("catalogue", "extra", "janno", "kin_edges", "status")
COHORT_KEYS = ("aadr", "historical_package", "ghalichi", "berel", "ulitau", "birlik_overlaps")
Q_SOURCES = {"damgaard", "gnecchi"}


def read_source_paths(source_root):
    """Check the inputs needed by the supplementary analyses before fitting models."""
    with (source_root / "sources.json").open(encoding="utf-8-sig") as stream:
        values = json.load(stream)
    if not isinstance(values, dict) or not all(isinstance(v, str) and v.strip() for v in values.values()):
        raise ValueError("sources.json must map source names to file or directory paths.")
    required = set(SOCIAL_KEYS + COHORT_KEYS)
    missing = required - values.keys()
    if missing:
        raise ValueError(f"Missing source keys: {', '.join(sorted(missing))}")
    paths = {key: (source_root / value).resolve() for key, value in values.items()}
    if not paths["extra"].is_dir():
        raise ValueError(f"Expected the additional-records directory at {paths['extra']}")
    for key in required - {"extra"}:
        if not paths[key].is_file():
            raise ValueError(f"Missing source file for {key}: {paths[key]}")
    for filename in ("additional_site_counts.csv", "additional_marker_records.csv", "berel_published_updates.csv"):
        if not (paths["extra"] / filename).is_file():
            raise ValueError(f"Missing source file: {paths['extra'] / filename}")
    for key in values.keys() - required:
        if not paths[key].exists():
            raise ValueError(f"Missing source path for {key}: {paths[key]}")
    return paths


def baseline_row(row):
    return (row.get("cohort", "AADR") == "AADR"
            and row.get("status", "all") == "all"
            and row.get("kin", "all_pairs") == "all_pairs")


def compare_tables(reference, observed, *, social_baseline=False, extra_outputs=(), skip=()):
    """Compare all available reference tables and reject unexpected output files."""
    expected_files = sorted(path for path in reference.glob("*.csv") if path.name not in skip)
    actual_names = {path.name for path in observed.glob("*.csv")}
    if not expected_files or {path.name for path in expected_files} | set(extra_outputs) != actual_names:
        raise ValueError(f"CSV inventory differs for {reference.name}: {sorted(actual_names)}")
    report = []
    with TemporaryDirectory() as temporary:
        for source in expected_files:
            expected = source
            if social_baseline:
                expected = Path(temporary) / source.name
                with source.open(encoding="utf-8-sig", newline="") as left, expected.open(
                    "w", encoding="utf-8", newline=""
                ) as right:
                    reader = csv.DictReader(left)
                    writer = csv.DictWriter(right, fieldnames=reader.fieldnames)
                    writer.writeheader()
                    writer.writerows(row for row in reader if baseline_row(row))
            result = compare_csv(expected, observed / source.name, rtol=1e-8, atol=1e-8)
            if result["status"] != "match":
                raise ValueError(f"Aggregate comparison failed: {result}")
            report.append({"file": source.name, "rows": result["rows"],
                           "max_abs_difference": result["maximum_absolute_numeric_difference"]})
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True,
                        help="A new directory outside this repository")
    parser.add_argument("--rscript", default="Rscript", help="Path to the Rscript executable")
    parser.add_argument("--private-data-dir", type=Path,
                        help="Directory containing sources.json or its parent project directory")
    parser.add_argument("--s4", type=Path, help="Gnecchi-Ruscone et al. (2021) Data file S4, in XLSX format")
    args = parser.parse_args()
    output = args.output.resolve()
    if output.exists() or output.is_relative_to(ROOT):
        parser.error("Choose a new output directory outside the repository.")
    source_cfg = {}
    if args.private_data_dir:
        folder = args.private_data_dir.resolve()
        if (folder / "data/sources.json").is_file() and not (folder / "sources.json").is_file():
            folder = folder / "data"
        args.private_data_dir = folder
        try:
            source_cfg = read_source_paths(folder)
        except (OSError, ValueError) as error:
            parser.error(str(error))
    if args.s4:
        args.s4 = args.s4.resolve()
        if not args.s4.is_file():
            parser.error(f"Missing Data file S4: {args.s4}")
    sys.path.insert(0, str(ROOT / "analysis_extensions/source_lineages"))
    from runtime import run_analysis
    return run_analysis(lambda: run_models(args, output, source_cfg), __file__)


def run_models(args, output, source_cfg):
    output.mkdir(parents=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONUTF8="1")
    report = {}

    def run(name, command, reference, *, social_baseline=False, extra_outputs=()):
        destination = output / name
        destination.mkdir()
        subprocess.run([*command, "--out", destination], cwd=ROOT, env=env, check=True)
        report[name] = compare_tables(reference, destination, social_baseline=social_baseline,
                                      extra_outputs=extra_outputs)

    rscript = [args.rscript, "--vanilla"]
    run("trend", [*rscript, HERE / "trend/trend.R", "--repo", ROOT], HERE / "trend/results")
    social = [sys.executable, HERE / "social/social.py", "--repo", ROOT]
    run("social_baseline", [*social, "--baseline-only"], HERE / "social/results", social_baseline=True)
    joint = [sys.executable, HERE / "joint/joint.py", "--repo", ROOT]
    if source_cfg:
        joint.extend(["--private-data-dir", args.private_data_dir.resolve()])
    run("joint", joint, HERE / "joint/results", social_baseline=not source_cfg)
    quality = output / "site_quality"
    quality.mkdir()
    sensitivity = HERE / "sensitivity"
    subprocess.run([*rscript, sensitivity / "qc_trend.R", "--repo", ROOT, "--out", quality],
                   cwd=ROOT, env=env, check=True)
    command = [sys.executable, sensitivity / "site_quality.py", "--out", quality]
    if source_cfg:
        command.extend(["--private-data-dir", args.private_data_dir])
    subprocess.run(command, cwd=ROOT, env=env, check=True)
    report["site_quality"] = compare_tables(
        sensitivity / "quality_results", quality, social_baseline=not source_cfg)
    expectation = [sys.executable, HERE / "h3_expectation/h3_permutation_audit.py",
                   "--project", ROOT, "--out", output / "h3_expectation"]
    if source_cfg:
        expectation.extend(["--data", args.private_data_dir])
    subprocess.run(expectation, cwd=ROOT, env=env, check=True)
    report["h3_expectation"] = compare_tables(
        HERE / "h3_expectation/results", output / "h3_expectation", social_baseline=not source_cfg)
    run("marker_depth", [sys.executable, HERE / "autosomal/depth_sensitivity.py", "--lineages",
                         ROOT / "analysis_extensions/source_lineages/results/source_lineages.csv"],
        HERE / "autosomal/results")
    counts = HERE / "cohort/results/ulitau_component_counts.csv"
    ulitau = output / "ulitau_sensitivity.csv"
    subprocess.run([sys.executable, HERE / "cohort/ulitau_aggregate.py", "--counts", counts, "--out", ulitau],
                   cwd=ROOT, env=env, check=True)
    aggregate = compare_csv(HERE / "cohort/results/ulitau_sensitivity.csv", ulitau)
    if aggregate["status"] != "match":
        raise ValueError(f"Source correction differs: {aggregate}")
    report["ulitau_sensitivity"] = aggregate
    if source_cfg:
        run("trend_publications", [*rscript, HERE / "trend/additional_h1.R", "--data",
                                  source_cfg["extra"] / "additional_site_counts.csv"], HERE / "trend/external")
        command = social[:]
        for key in SOCIAL_KEYS:
            command.extend(["--" + key.replace("_", "-"), source_cfg[key]])
        run("social_publications", command, HERE / "social/results")
        command = [sys.executable, HERE / "cohort/build_cohort.py", "--repo", ROOT]
        for key in COHORT_KEYS:
            command.extend(["--" + key.replace("_", "-"), source_cfg[key]])
        run("source_cohort", command, HERE / "cohort/results",
            extra_outputs=("S5_individuals_private.csv", "S5_source_records_private.csv",
                           "historical_match_check.csv"))
        expected = json.loads((HERE / "cohort/results/cohort_manifest.json").read_text("utf-8"))
        actual = json.loads((output / "source_cohort/cohort_manifest.json").read_text("utf-8"))
        if expected != actual:
            raise ValueError("Source cohort provenance differs from reference")
        missing = Q_SOURCES - source_cfg.keys()
        if missing:
            report["q"] = "Skipped. Missing source keys for Y-Q: " + ", ".join(sorted(missing))
        else:
            run("q", [sys.executable, HERE / "q/check_q.py", "--project", ROOT,
                      "--data", args.private_data_dir], HERE / "q/results",
                extra_outputs=("S5_Q_SNP_private.csv",))
    else:
        report["publication_refits"] = "Not run. Add --private-data-dir to refit from the source supplement."
        report["q"] = "Skipped. Y-Q nomenclature requires --private-data-dir."
    report["sensitivity"] = run_sensitivity(output, env, source_cfg, args.s4)
    (output / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Comparison with reference tables: {output / 'comparison.json'}")


def run_sensitivity(output, env, sources, workbook):
    """Run public temporal and spatial checks, plus the checks supported by supplied inputs."""
    scripts = HERE / "sensitivity"
    destination = output / "sensitivity"
    skipped = {}
    extra = []

    def execute(script, *arguments):
        subprocess.run([sys.executable, scripts / script, *arguments], cwd=ROOT, env=env, check=True)

    execute("time_geography.py", ROOT, "--out", destination)
    if sources:
        # The standalone script uses supplement names. Supply the matching tables from
        # this run, including the newly computed denominator and permutation checks.
        catalogue = ROOT / "analysis_extensions/source_lineages/results"
        inputs = {
            "S1_people.csv": catalogue / "source_lineages.csv",
            "S5_mt_updates.csv": catalogue / "mt_publication_crosswalk.csv",
            "S5_Berel_updates.csv": sources["extra"] / "berel_published_updates.csv",
            "S5_added_records.csv": sources["extra"] / "additional_marker_records.csv",
            "S5_individuals_private.csv": output / "source_cohort/S5_individuals_private.csv",
            "plan_tests.csv": output / "joint/plan_tests.csv",
            "h3_null_means.csv": output / "h3_expectation/h3_null_means.csv",
        }
        with TemporaryDirectory(dir=output) as folder:
            for name, source in inputs.items():
                shutil.copyfile(source, Path(folder) / name)
            execute("eleke_sensitivity.py", "--tables", folder, "--out", destination)
    else:
        skipped["S4_Eleke_sensitivity.csv"] = "requires --private-data-dir"
    if workbook:
        execute("gnecchi_s4.py", workbook, destination)
        execute("check_group_profiles.py", destination / "S5_Gnecchi_models.csv")
        # Per-model extracts are derived locally from the publisher's workbook.
        extra = ["S5_Gnecchi_models.csv", "S5_Gnecchi_added.csv", "S5_Gnecchi_common.csv"]
    else:
        for name in ("S5_Gnecchi_ranges.csv", "S5_source_rights_added.csv"):
            skipped[name] = "requires --s4"
    checks = compare_tables(scripts / "results", destination, skip=skipped, extra_outputs=extra)
    return {"compared": checks, "skipped": skipped, "local_extracts": extra}


if __name__ == "__main__":
    main()

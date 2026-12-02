"""Recalculate the 2 December analysis plan and compare aggregate results."""
import argparse
import csv
import json
import os
from pathlib import Path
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


def compare_tables(reference, observed, *, social_baseline=False, extra_outputs=()):
    expected_files = sorted(reference.glob("*.csv"))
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
                        help="Supplement directory containing sources.json")
    args = parser.parse_args()
    output = args.output.resolve()
    if output.exists() or output.is_relative_to(ROOT):
        parser.error("Choose a new output directory outside the repository.")
    source_cfg = {}
    if args.private_data_dir:
        try:
            source_cfg = read_source_paths(args.private_data_dir.resolve())
        except (OSError, ValueError) as error:
            parser.error(str(error))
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
    else:
        report["publication_refits"] = "Not run. Add --private-data-dir to refit from the source supplement."
    (output / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Verified planned analyses. See {output / 'comparison.json'}")


if __name__ == "__main__":
    main()

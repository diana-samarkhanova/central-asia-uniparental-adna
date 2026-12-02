"""Run the retrospective lineage analyses into a new directory and compare the statistical tables."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

from reproduce import compare_csv


ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "results/review-reanalysis"
CODED = ROOT / "data/derived/central_asia_analysis_input_v1.csv"
SOURCES = ROOT / "analysis_extensions/source_lineages/results"
TRAJECTORIES = ROOT / "analysis_extensions/review_trajectories"
TURNOVER = ROOT / "analysis_extensions/review_reanalysis"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    out = args.output.resolve()
    if out.is_relative_to(ROOT) or out.exists():
        parser.error("--output must be a new directory outside the source tree")
    out.mkdir(parents=True)
    spec = REF / "specifications"
    traj = out / "trajectories"
    (out / "sources").mkdir()
    steps = [
        [sys.executable, spec / "run_specs.py", "--output", out / "specifications"],
        [sys.executable, spec / "run_power.py", "--output", out / "specifications"],
        [args.rscript, TRAJECTORIES / "review.R", CODED, traj, SOURCES / "source_lineages.csv"],
        [args.rscript, TRAJECTORIES / "date_draws.R", CODED, SOURCES / "source_lineages.csv",
         traj / "date_draw_sensitivity.csv"],
        [args.rscript, TRAJECTORIES / "figure.R", traj],
        [args.rscript, TRAJECTORIES / "review.R", CODED, traj / "publication_mt_sensitivity",
         SOURCES / "source_lineages.csv", SOURCES / "mt_publication_crosswalk.csv"],
        [sys.executable, TURNOVER / "site_turnover.py", "--input", CODED, "--out", out / "turnover"],
        [sys.executable, TURNOVER / "neutral_continuity.py", "--input", CODED, "--out", out / "turnover"],
        [sys.executable, SOURCES.parent / "koken_sensitivity.py", "--out",
         out / "sources/koken_site_sensitivity.csv"],
    ]
    env = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}
    for index, command in enumerate(steps, 1):
        print(f"{index}/{len(steps)} {Path(command[1]).name}", flush=True)
        with (out / f"step_{index}.log").open("w", encoding="utf-8") as log:
            subprocess.run(command, check=True, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
    comparisons = []
    for reference in sorted(REF.rglob("*.csv")):
        relative = reference.relative_to(REF)
        if reference.name == "run_inputs.csv":
            # Runtime version is recorded independently on the machine making the run.
            import csv
            def provenance(path):
                with path.open(encoding="utf-8-sig", newline="") as stream:
                    return [{k: v for k, v in row.items() if k != "r_version"} for row in csv.DictReader(stream)]
            status = "match" if provenance(reference) == provenance(out / relative) else "different"
            row = {"status": status}
        else:
            row = compare_csv(reference, out / relative)
        comparisons.append({**row, "file": relative.as_posix()})
    comparisons.append({
        **compare_csv(SOURCES / "koken_site_sensitivity.csv", out / "sources/koken_site_sensitivity.csv"),
        "file": "sources/koken_site_sensitivity.csv",
    })
    report = out / "comparison.json"
    report.write_text(json.dumps(comparisons, indent=2) + "\n", encoding="utf-8")
    failures = [r for r in comparisons if r["status"] != "match"]
    if failures:
        raise SystemExit(f"{len(failures)} tables differ. See {report}")
    print(f"All {len(comparisons)} reference tables matched. See {report}")


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "analysis_extensions/source_lineages"))
    from runtime import run_analysis
    run_analysis(main, __file__)

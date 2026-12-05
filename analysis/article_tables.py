"""Tabulate catalogue coverage and the three time models in Tables 1–3."""
import argparse
import csv
import io
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis_extensions/source_lineages"))
from runtime import corrected_catalogue


def counts(people):
    """Count a person once per reported marker, including basal calls."""
    return [len(people), len({r["site_key"] for r in people}),
            sum(bool(r["mt_reported"]) for r in people),
            sum(r["molecular_sex"] == "M" for r in people),
            sum(bool(r["y_reported"]) for r in people),
            sum(r["direct_date"].lower() == "true" for r in people)]


def coverage(rows, field):
    groups = defaultdict(list)
    for row in rows:
        groups[row[field]].append(row)
    yield [field, "people", "sites", "mtDNA_calls", "men", "Y_calls", "direct_dates"]
    for key, people in sorted(groups.items()):
        yield [key, *counts(people)]
    if field == "country":
        yield ["Total", *counts(rows)]


def models(grid):
    """Take the baseline models and the two-marker Holm adjustment within each fit."""
    grouped = defaultdict(dict)
    for row in grid:
        if row["scenario"] != "baseline" or row["omitted_study"]:
            continue
        cell = grouped[int(row["minimum_calls"]), row["marker"]]
        if row["time_basis"] in cell:
            raise ValueError("Duplicate model in the baseline grid")
        cell[row["time_basis"]] = row
    yield ["marker", "minimum_calls", "profiles", "period_partial_r2",
           "period_p_holm", "linear_p_holm", "spline_p_holm"]
    for (minimum, marker), group in sorted(grouped.items(), key=lambda x: (x[0][0], x[0][1] == "Y")):
        period = group["categorical period"]
        yield [marker, minimum, period["analysed_profiles"], period["partial_r2"],
               *(group[key]["holm_two_markers"] for key in
                 ("categorical period", "linear year", "cubic B-spline year"))]


def write_tables(output, grid):
    rows = list(csv.DictReader(io.StringIO(corrected_catalogue(ROOT / "analysis_extensions/source_lineages/results/source_lineages.csv").decode())))
    with grid.open(encoding="utf-8-sig", newline="") as f:
        fitted = list(csv.DictReader(f))
    output.mkdir(parents=True, exist_ok=False)
    for name, data in (("table1", coverage(rows, "country")),
                       ("table2", coverage(rows, "analysis_bin")), ("table3", models(fitted))):
        with (output / f"{name}.csv").open("w", encoding="utf-8", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--grid", type=Path, default=ROOT /
                        "analysis_extensions/review_reanalysis/current_results/specification_grid.csv")
    args = parser.parse_args()
    write_tables(args.output, args.grid)

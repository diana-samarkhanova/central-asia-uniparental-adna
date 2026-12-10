"""Sensitivity to AADR quality assessments and to burial-site coding (Table S4)."""
import argparse
import csv
from pathlib import Path
import re
import sys
from statistics import mean

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from analysis_extensions.planned_analysis.joint.joint import WINDOWS, load_cohorts, plan_rows
from analysis_extensions.planned_analysis.h3_expectation.h3_permutation_audit import eligible_cells, exact_values
from analysis_extensions.planned_analysis.social.social import read
from analysis_extensions.planned_analysis.reproduce import read_source_paths

# Ghalichi records that share the main site code despite discordant coordinates.
SITES = {"berel": "SITE0011", "birlik": "SITE0014", "akbeit": "SITE0003",
         "serekty": "SITE0082", "eleke_sazy": "SITE0024"}
COLUMNS = ("scenario cohort hypothesis window definition men sites cells "
           "estimate_pp ci_low_pp ci_high_pp p_perm expected_h3_pp").split()


def koktubek_sectors(janno, people):
    """Read the field identifier: the shorter Site label omits the sector twice."""
    ids = {r["id"] for r in people if r["site"] == "Koktubek"}
    sectors = {}
    for r in janno:
        key = r["Poseidon_ID"]
        if key in ids:
            match = re.match(r"Kokt[ou]bek\s+(II|I)\b", r["Collection_ID"], re.I)
            if not match or key in sectors:
                raise ValueError(f"Check the Koktubek collection identifier for {key}")
            sectors[key] = match[1].upper()
    if set(sectors) != ids or set(sectors.values()) != {"I", "II"}:
        raise ValueError("Expected a collection identifier for each man at Koktubek I and II")
    return sectors


def recode(people, added_ids, separate, sectors):
    """Relabel sites in the additional series. Keep every original person and call."""
    result = []
    for row in people:
        site = row["site"]
        if row["id"] in added_ids:
            if site in separate:
                site += "_Ghalichi"
            if row["id"] in sectors:
                site = "Koktubek " + sectors[row["id"]]
        result.append(dict(row, site=site))
    return result


def scenarios(cohorts, passed, janno):
    original = cohorts["AADR"]
    yield "baseline", {"AADR": original}
    yield "quality_pass", {"AADR": [r for r in original if r["id"] in passed]}
    if janno is None:
        return
    added = cohorts["external_only"]
    ids = {r["id"] for r in added}
    sectors = koktubek_sectors(janno, added)
    both = {key: cohorts[key] for key in ("external_only", "combined")}
    yield "baseline", both
    yield "split_koktubek", {key: recode(rows, ids, set(), sectors) for key, rows in both.items()}
    combined = cohorts["combined"]
    for name, site in SITES.items():
        if not any(r["site"] == site for r in added) or not any(r["site"] == site for r in original):
            raise ValueError(f"Site not present in both sources: {name}")
        yield "split_" + name, {"combined": recode(combined, ids, {site}, {})}
    for label, split in (("split_five", {}), ("split_five_and_koktubek", sectors)):
        yield label, {"combined": recode(combined, ids, set(SITES.values()), split)}


def summarize(scenario, cohorts):
    """Repeat the Table 4 estimators after applying each scenario's eligibility rules."""
    components = {name: {cell: exact_values(blocks) for cell, blocks in eligible_cells(group).items()}
                  for name, group in cohorts.items()}
    for row in plan_rows(cohorts):
        if row["omitted_cell"] or row["estimate"] == "":
            continue
        record = {key: row[key] for key in ("cohort", "hypothesis", "window", "definition",
                                            "sites", "cells", "p_perm")}
        record.update(scenario=scenario, men=row["paired_men"])
        for key in ("estimate", "ci_low", "ci_high"):
            record[key + "_pp"] = "" if row[key] == "" else round(100 * row[key], 8)
        if row["hypothesis"] == "H3":
            values = [v for (_, period), v in components[row["cohort"]].items()
                      if period in WINDOWS[row["window"]]]
            if abs(mean(x[0] for x in values) - row["estimate"]) > 1e-10:
                raise ValueError("H3 pair weights disagree with the direct site averages")
            record["expected_h3_pp"] = round(float(100 * mean(x[1] for x in values)), 8)
        yield record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--private-data-dir", type=Path)
    args = parser.parse_args()
    args.repo = ROOT
    args.baseline_only = args.private_data_dir is None
    args.kin_edges = None
    janno = None
    if not args.baseline_only:
        paths = read_source_paths(args.private_data_dir)
        for key, value in paths.items():
            setattr(args, key, value)
        janno = read(paths["ghalichi"], "\t")
    catalog = read(ROOT / "analysis_extensions/source_lineages/results/source_lineages.csv")
    if not catalog or "coordinate_status" not in catalog[0]:
        raise ValueError("Run reproduce.py to prepare the analysis catalogue")
    passed = {r["individual_id"] for r in catalog if r["strict_qc"].lower() == "true"}
    groups = load_cohorts(args)
    rows = [r for name, group in scenarios(groups, passed, janno) for r in summarize(name, group)]
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / "site_quality.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()

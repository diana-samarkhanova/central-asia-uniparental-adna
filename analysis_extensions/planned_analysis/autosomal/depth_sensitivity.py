"""Reproduce aggregate tables on the nomenclature depth of maternal and paternal calls."""
import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

MATERNAL = set("ABCDFGYZ")
PATERNAL = set("CDNOQ")
REGION = {"Kazakhstan", "Kyrgyzstan"}


def read(path, delimiter=","):
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def write(path, rows):
    if not rows:
        raise ValueError(f"No rows for {path}")
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def standardized_depth(row):
    # Retain an explicit named stem. Downstream tip qualifications are permitted
    # ("Q1b2~", "C4a'b'c"). Never infer a stem from a terminal SNP on its own.
    mt = re.match(r"^([A-Z]+[0-9]+)", row["mt_reported"])
    y = re.match(r"^([A-Z][0-9]+[a-z])", row["y_isogg_reported"])
    return (mt.group(1) if mt else "", y.group(1) if y else "")


def pct(a, n):
    return round(100*a/n, 3) if n else ""


def depth_audit(rows, out):
    by_study = defaultdict(list)
    for r in rows:
        r["mt_stem"], r["y_stem"] = standardized_depth(r)
        by_study[(r["study_key"], r["publication"])].append(r)
    source_depth = []
    for (study, name), part in sorted(by_study.items()):
        source_depth.append(dict(study_key=study, study=name, people=len(part),
            mt_named=sum(bool(r["mt_macro"]) for r in part),
            mt_stem_resolved=sum(bool(r["mt_stem"]) for r in part),
            y_named=sum(r["y_macro"] not in {"","Basal/unresolved"} for r in part),
            y_stem_resolved=sum(bool(r["y_stem"]) for r in part)))
    write(out/"S6_depth_by_study.csv", source_depth)
    depth = []
    for period in [f"B{i}" for i in range(1,9)] + ["B1-B3","B4-B8","all"]:
        for rule in ["original", "explicit_stem"]:
            bins = ({"B1","B2","B3"} if period=="B1-B3" else
                    {"B4","B5","B6","B7","B8"} if period=="B4-B8" else {period})
            part = [r for r in rows if r["country"] in REGION and (period=="all" or r["analysis_bin"].split()[0] in bins)]
            m = [r for r in part if r["mt_macro"] and (rule=="original" or r["mt_stem"])]
            y = [r for r in part if r["y_macro"] not in {"","Basal/unresolved"} and (rule=="original" or r["y_stem"])]
            mids = {r["individual_id"] for r in m}
            p = [r for r in y if r["individual_id"] in mids and r["molecular_sex"]=="M"]
            mt8 = sum(r["mt_macro"] in MATERNAL for r in m)
            r1 = sum(r["y_subclade"] in {"R1a","R1b"} for r in y)
            paired_mt8 = sum(r["mt_macro"] in MATERNAL for r in p)
            paired_y = sum(r["y_macro"] in PATERNAL for r in p)
            depth.append(dict(region="Kazakhstan+Kyrgyzstan", cohort="original_AADR", period=period,depth_rule=rule,
                mt8_n=mt8, mt_total=len(m), mt8_pct=pct(mt8,len(m)),
                R1ab_n=r1, Y_total=len(y), R1ab_pct=pct(r1,len(y)),
                paired_men=len(p), paired_mt8_n=paired_mt8, paired_y_set_n=paired_y,
                paired_Q_n=sum(r["y_macro"]=="Q" for r in p), Y_minus_mt_pp=pct(paired_y-paired_mt8,len(p))))
    write(out/"S6_depth_sensitivity.csv", depth)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lineages", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    depth_audit(read(args.lineages), args.out)


if __name__ == "__main__":
    main()

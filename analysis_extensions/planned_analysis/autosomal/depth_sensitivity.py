"""Compare lineage frequencies before and after requiring a named haplogroup stem."""
import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

MATERNAL = set("ABCDFGYZ")
PATERNAL = set("CDNOQ")
REGION = {"Kazakhstan", "Kyrgyzstan"}
ANCESTRAL_Y = {"F", "K", "P"}
EARLY = ("B1", "B2", "B3")
LATE = ("B4", "B5", "B6", "B7", "B8")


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
    # The catalogue reconciles the reported call and the ISOGG label. A
    # conflicting Y label or a terminal SNP alone cannot establish this stem.
    mt = row["mt_subclade"]
    y = row["y_subclade"]
    mt_match = re.fullmatch(r"(HV|[A-Z])[0-9]+", mt)
    y_match = re.fullmatch(r"([A-T])[0-9]+[a-z]", y)
    return (mt if mt_match and mt_match[1] == row["mt_macro"] else "",
            y if y_match and y_match[1] == row["y_macro"] else "")


def named_mt(row):
    return re.fullmatch(r"HV|[A-Z]", row["mt_macro"]) is not None


def named_y(row):
    return re.fullmatch(r"[A-T]", row["y_macro"]) is not None


def pct(count, total):
    return round(100 * count / total, 3) if total else ""


def depth_by_study(rows):
    by_study = defaultdict(list)
    for row in rows:
        by_study[(row["study_key"], row["publication"])].append(row)
    source_depth = []
    for (study_key, publication), people in sorted(by_study.items()):
        source_depth.append(dict(
            study_key=study_key, study=publication, people=len(people),
            mt_named=sum(named_mt(row) for row in people),
            mt_stem_resolved=sum(bool(row["mt_stem"]) for row in people),
            y_named=sum(named_y(row) for row in people),
            y_stem_resolved=sum(bool(row["y_stem"]) for row in people),
        ))
    return source_depth


def frequencies(people, period, rule):
    mt_calls = [row for row in people if named_mt(row)]
    y_calls = [row for row in people if named_y(row) and row["y_macro"] not in ANCESTRAL_Y]
    if rule == "explicit_stem":
        mt_calls = [row for row in mt_calls if row["mt_stem"]]
        y_calls = [row for row in y_calls if row["y_stem"]]

    # Both marker frequencies in the paired contrast use the same men.
    mt_ids = {row["individual_id"] for row in mt_calls}
    paired_men = [row for row in y_calls
                  if row["molecular_sex"] == "M" and row["individual_id"] in mt_ids]
    mt8 = sum(row["mt_macro"] in MATERNAL for row in mt_calls)
    # R and R1 resolve the macrogroup for H2, but cannot distinguish R1a/b from other R.
    r1ab_calls = [row for row in y_calls if row["y_macro"] != "R" or
                  (row["y_subclade"] != "R1" and re.fullmatch(r"R[0-9]+[a-z]?", row["y_subclade"]))]
    r1ab = sum(row["y_macro"] == "R" and row["y_subclade"] in {"R1a", "R1b"} for row in r1ab_calls)
    paired_mt8 = sum(row["mt_macro"] in MATERNAL for row in paired_men)
    paired_y = sum(row["y_macro"] in PATERNAL for row in paired_men)
    return dict(
        region="Kazakhstan+Kyrgyzstan", cohort="original_AADR", period=period, depth_rule=rule,
        mt8_n=mt8, mt_total=len(mt_calls), mt8_pct=pct(mt8, len(mt_calls)),
        R1ab_n=r1ab, Y_total=len(r1ab_calls), R1ab_pct=pct(r1ab, len(r1ab_calls)),
        paired_men=len(paired_men), paired_mt8_n=paired_mt8, paired_y_set_n=paired_y,
        paired_Q_n=sum(row["y_macro"] == "Q" for row in paired_men),
        Y_minus_mt_pp=pct(paired_y - paired_mt8, len(paired_men)),
    )


def depth_audit(rows, out):
    for row in rows:
        row["mt_stem"], row["y_stem"] = standardized_depth(row)
    write(out / "S6_depth_by_study.csv", depth_by_study(rows))

    region = [row for row in rows if row["country"] in REGION]
    periods = {period: (period,) for period in EARLY + LATE}
    periods.update({"B1-B3": EARLY, "B4-B8": LATE, "all": None})
    estimates = []
    for period, bins in periods.items():
        people = region if bins is None else [
            row for row in region if row["analysis_bin"].split()[0] in bins
        ]
        for rule in ("original", "explicit_stem"):
            estimates.append(frequencies(people, period, rule))
    write(out / "S6_depth_sensitivity.csv", estimates)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lineages", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    depth_audit(read(args.lineages), args.out)


if __name__ == "__main__":
    main()

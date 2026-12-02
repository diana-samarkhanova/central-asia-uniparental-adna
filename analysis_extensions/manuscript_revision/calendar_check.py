"""Check how BCE notation affects boundary crossing, using the public AADR source table."""
import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from analysis.lineage_rules import PERIOD_CUTS
PATTERN = re.compile(r"^(\d+)\s*(BCE|CE)?\s*-\s*(\d+)\s*(BCE|CE)$")


def bounds(value, historical_offset):
    text = re.split(r"[([]", value.upper())[0].strip().replace("CAL", "")
    match = PATTERN.fullmatch(text)
    if not match:
        return None
    low, era_low, high, era_high = match.groups()
    era_low = era_low or era_high
    result = tuple(historical_offset - int(age) if era == "BCE" else int(age)
                   for age, era in ((low, era_low), (high, era_high)))
    return result if result[0] <= result[1] else None


def crosses(interval):
    return any(interval[0] < cut <= interval[1] for cut in PERIOD_CUTS)


def main():
    with Path(sys.argv[1]).open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    comparison = []
    for row in rows:
        nominal = bounds(row["date_display"], 0)
        historical = bounds(row["date_display"], 1)
        if nominal is None or historical is None:
            print("Excluded printed interval", row["individual_id"], row["date_display"])
            continue
        midpoint = 1950 - float(row["date_bp"])
        if not nominal[0] <= midpoint <= nominal[1]:
            print("Numeric date outside printed interval", row["individual_id"], midpoint, nominal)
        pair = (crosses(nominal), crosses(historical))
        comparison.append(pair)
        if pair[0] != pair[1]:
            print("Crossing differs with coding", row["individual_id"], nominal, historical)
    print("All records", len(rows), "usable bounds", len(comparison))
    for i, name in enumerate(("nominal BCE = -n", "historical BCE = 1 - n")):
        count = sum(x[i] for x in comparison)
        print(name, count, f"{100 * count / len(comparison):.3f}%")


if __name__ == "__main__":
    main()

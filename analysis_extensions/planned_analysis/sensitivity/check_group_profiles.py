"""Compare the group-level estimates in S5 with accepted Data file S4 models."""

import argparse
import csv
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

PROFILES = Path(__file__).resolve().parents[1] / "autosomal/extended/S5_autosomal_group_profiles.csv"


def check(models, profiles=PROFILES):
    """Check reported ranges, components and source cells for each Gnecchi target."""
    by_target = defaultdict(list)
    with models.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream)
        next(rows)
        for row in rows:
            target, component, _, pct, _, sheet, coef, _, p, accepted, cell, sources, _ = row
            if accepted != "YES" or float(p) <= 0.05 or "Turan_ChL" in sources.split(";"):
                continue
            if abs(100 * float(coef) - float(pct)) > 0.00005:
                raise ValueError(f"Coefficient and percentage disagree at {sheet} {cell}")
            by_target[target].append((component, Decimal(pct), sheet, cell))

    seen = set()
    with profiles.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["study"] != "Gnecchi2021":
                continue
            target = row["target_in_S4"]
            if target not in by_target:
                raise ValueError(f"No accepted model for {target}")
            seen.add(target)
            components, values, sheets, cells = zip(*by_target[target])
            location = f"S4 / {sheets[0]} / {', '.join(cells)}"
            if (set(components) != {row["published_target_component"]}
                    or len(set(sheets)) != 1 or row["source_location"] != location
                    or len(values) != int(row["n_models"])
                    or (min(values), max(values)) != (Decimal(row["min_pct"]), Decimal(row["max_pct"]))):
                raise ValueError(f"Check the model range and source cells for {target}")
            point = row["published_target_percentage"]
            if (len(values) == 1 and (not point or Decimal(point) != values[0])
                    or len(values) > 1 and point):
                raise ValueError(f"Unexpected single estimate for {target}")
    if not seen or set(by_target) != seen:
        raise ValueError("The accepted models and the group profiles cover different targets")
    return len(seen)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("models", type=Path, help="S5_Gnecchi_models.csv produced by gnecchi_s4.py")
    print(f"Compared group profiles for {check(parser.parse_args().models)} targets.")


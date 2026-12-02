"""Lineage eligibility, calendar bins and site-level intervals for the manuscript.

lineage_rules.tsv supplies the same definitions to base R. Marker assignments in
this module come from the original calls reconciled by source_lineages/build.py.
"""
from bisect import bisect_right
import csv
from pathlib import Path
import re

import numpy as np


with Path(__file__).with_suffix(".tsv").open(encoding="utf-8", newline="") as stream:
    RULES = {row["name"]: row["value"] for row in csv.DictReader(stream, delimiter="\t")}

MT8 = frozenset(RULES["mt_set"].split(","))
Y5 = frozenset(RULES["y_set"].split(","))
Y4 = Y5 - {"Q"}
NORTH = frozenset(RULES["north"].split(","))
ANCESTRAL_Y = frozenset(RULES["excluded_y_macro"].split(","))
BASAL_BRANCHES = frozenset(RULES["excluded_y_branch"].split(","))
R_AMBIGUOUS = frozenset(RULES["r_ambiguous"].split(","))
R_TARGET = frozenset(RULES["r_target"].split(","))
PERIOD_STARTS = tuple(map(int, RULES["period_starts"].split(",")))
LAST_YEAR = int(RULES["last_year"])
PERIOD_CUTS = PERIOD_STARTS[1:]
EARLY = tuple(f"B{i}" for i in range(1, 4))
LATE = tuple(f"B{i}" for i in range(4, 9))
WINDOWS = {
    **{f"B{i}": {i} for i in range(1, len(PERIOD_STARTS) + 1)},
    "B1-3": {1, 2, 3}, "B4-8": set(range(4, 9)), "B6-8": {6, 7, 8},
    "all": set(range(1, 9)),
}
CONFIDENCE = float(RULES["confidence"])
TAIL = round((1 - CONFIDENCE) / 2, 12)


def period_for_year(year):
    """Assign a midpoint on the project's signed calendar scale; the lower edge is inclusive."""
    if PERIOD_STARTS[0] <= year <= LAST_YEAR:
        return bisect_right(PERIOD_STARTS, year)
    return None


def named_mt(macro):
    return bool(re.fullmatch(RULES["mt_macro_pattern"], macro))


def named_y(macro):
    return bool(re.fullmatch(RULES["y_macro_pattern"], macro))


def eligible_y(macro, branch=""):
    return named_y(macro) and macro not in ANCESTRAL_Y and not (
        macro == "A" and branch in BASAL_BRANCHES
    )


def standardized_stems(mt, y, mt_branch, y_branch):
    """Accept named branches whose root agrees with the corresponding macrogroup."""
    m = re.fullmatch(RULES["mt_stem_pattern"], mt_branch)
    p = re.fullmatch(RULES["y_stem_pattern"], y_branch)
    return (mt_branch if m and m[1] == mt else "",
            y_branch if p and p[1] == y else "")


def classify_lineages(mt_macro, y_macro, mt_sub, y_sub):
    m = mt_macro if named_mt(mt_macro) else ""
    y = y_macro if eligible_y(y_macro, y_sub) else ""
    ms, ys = standardized_stems(m, y, mt_sub, y_sub)
    return m, y, ms, ys


def r1ab_membership(macro, branch):
    """Return True, False or None when a Y call cannot resolve R1a/R1b membership."""
    if not eligible_y(macro, branch):
        return None
    if macro != "R":
        return False
    normalized = branch.upper()
    if normalized in R_AMBIGUOUS or not re.fullmatch(RULES["r_resolved_pattern"], normalized):
        return None
    return normalized in R_TARGET


def percentile_interval(values):
    # R type 7 and NumPy "linear" interpolate between the same order statistics.
    if RULES["percentile_type"] != "7":
        raise ValueError("Unsupported quantile type")
    return tuple(np.quantile(values, [TAIL, 1 - TAIL], method="linear"))


def site_ratio_interval(site_numerators, site_denominators, draws, generator):
    """Resample sites with replacement and form the ratio of the two resampled sums."""
    counts = np.column_stack((site_numerators, site_denominators))
    n = len(counts)
    if n < 2 or draws < 2 or not np.all(np.isfinite(counts)) or np.any(counts[:, 1] <= 0):
        raise ValueError("A site interval requires two sites, finite counts, positive denominators and at least two draws")
    weights = generator.multinomial(n, np.full(n, 1 / n), size=draws)
    totals = weights @ counts
    return percentile_interval(totals[:, 0] / totals[:, 1])


def jackknife_interval(estimate, leave_one_out):
    """Delete one complete site per replicate; all sites must yield an estimate."""
    from scipy.stats import t
    values = np.asarray(leave_one_out, dtype=float)
    n = len(values)
    if n < 3 or not np.isfinite(values).all():
        raise ValueError("The jackknife interval requires at least three finite deletions")
    se = np.sqrt((n - 1) / n * np.sum((values - values.mean()) ** 2))
    margin = t.ppf(1 - TAIL, n - 1) * se
    return estimate - margin, estimate + margin

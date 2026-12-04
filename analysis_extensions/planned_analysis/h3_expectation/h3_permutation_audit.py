"""Audit H3 at commit 315d67e. Use a public checkout or the unpacked author kit.

Example: python h3_permutation_audit.py --project 04_Author_only --out h3_audit
Requires the analysis environment specified in the project's requirements.txt.
The exact expectation is a separate rational-arithmetic calculation. The empirical
mean, Monte Carlo SE and tail probabilities use the project's original 9,999 draws.
"""
import argparse
import csv
import json
import math
import shutil
import sys
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

import numpy as np

sys.dont_write_bytecode = True


def load_inputs(project, data):
    if (project / "04_Author_only").is_dir():
        project = project / "04_Author_only"
    if (project / "analysis_source").is_dir():
        data = data or project / "data"
        project = project / "analysis_source"
    src = project / "analysis_extensions/source_lineages"
    sys.path[:0] = [str(src), str(project)]
    from runtime import corrected_catalogue
    from analysis_extensions.planned_analysis.joint import joint

    with TemporaryDirectory() as tmp:
        # Only two corrected-input tables are needed. Never edit the input archive.
        root = Path(tmp)
        source = src / "results"
        shadow = root / "analysis_extensions/source_lineages/results"
        shadow.mkdir(parents=True)
        name = "source_lineages.csv"
        (shadow / name).write_bytes(corrected_catalogue(source / name))
        options = argparse.Namespace(repo=root, baseline_only=data is None, kin_edges=None)
        if data:
            shutil.copyfile(source / "mt_publication_crosswalk.csv", shadow / "mt_publication_crosswalk.csv")
            paths = json.loads((data / "sources.json").read_text(encoding="utf-8-sig"))
            for key in ("catalogue", "janno", "kin_edges", "extra", "status"):
                setattr(options, key, data / paths[key])
        cohorts = joint.load_cohorts(options)
    reference = project / "analysis_extensions/planned_analysis/joint/results/plan_tests.csv"
    with reference.open(encoding="utf-8-sig", newline="") as stream:
        rows = [row for row in csv.DictReader(stream) if row["hypothesis"] == "H3"
                and row["cohort"] in cohorts]
    return cohorts, joint, rows


def eligible_cells(people):
    groups = defaultdict(lambda: defaultdict(list))
    for r in people:
        if r["sex"] == "M" and r["m"] and r["y"]:
            groups[r["country"], r["p"]][r["site"]].append(r)
    result = {}
    for key, sites in sorted(groups.items()):
        kept = {site: rows for site, rows in sites.items() if len(rows) >= 2}
        if len(kept) >= 2:
            result[key] = kept
    return result


def exact_values(sites):
    """Direct average over eligible sites and site pairs, preserving study slots.

    Two slots from a single study receive distinct people (sampling without
    replacement). For two different studies, the selections are independent.
    A man's Y and mtDNA labels always travel together.
    """
    by_study = defaultdict(list)
    for members in sites.values():
        for r in members:
            by_study[r["study"]].append(r)

    def difference(a, b):
        return int(a["y"] == b["y"]) - int(a["m"] == b["m"])

    def expected(a, b):
        left, right = by_study[a], by_study[b]
        pairs = combinations(left, 2) if a == b else product(left, right)
        return mean(Fraction(difference(i, j)) for i, j in pairs)

    expected_by_study = {(a, b): expected(a, b) for a, b in product(by_study, repeat=2)
                         if a != b or len(by_study[a]) > 1}

    def average(pair_score):
        within = mean(mean(pair_score(i, j) for i, j in combinations(group, 2))
                      for group in sites.values())
        between = mean(mean(pair_score(i, j) for i, j in product(group, other))
                       for group, other in combinations(sites.values(), 2))
        return within - between

    observed = average(lambda i, j: Fraction(difference(i, j)))
    null = average(lambda i, j: expected_by_study[i["study"], j["study"]])
    return observed, null


def cell_results(sites, joint):
    obs, null = exact_values(sites)
    records = tuple(sorted((site, r["study"], r["id"], r["m"], r["y"])
                           for site, group in sites.items() for r in group))
    components, draws, movable = joint.cell_structure(records, joint.DRAW_COUNT)
    mw, mb, yw, yb = components
    if not math.isclose(float(obs), (yw - yb) - (mw - mb), abs_tol=1e-12):
        raise ValueError("Observed statistic differs from the project implementation")
    return obs, null, draws, movable


def summarize(results):
    obs, null, sims, blocks = zip(*results)
    observed, expected = mean(obs), mean(null)
    draws = np.mean(sims, axis=0)
    p = ""
    if np.ptp(draws) > 1e-12:
        lower = np.count_nonzero(draws <= float(observed) + 1e-12)
        upper = np.count_nonzero(draws >= float(observed) - 1e-12)
        p = min(1.0, 2 * (min(lower, upper) + 1) / (len(draws) + 1))
    return dict(observed_pp=float(100 * observed), expected_exact_pp=float(100 * expected),
                expected_mc_pp=100 * draws.mean(), mc_se_mean_pp=100 * draws.std(ddof=1) / math.sqrt(len(draws)),
                observed_minus_expected_pp=float(100 * (observed - expected)),
                null_sd_pp=100 * draws.std(ddof=1), p_perm=p, movable_blocks=sum(blocks),
                draws=len(draws) if sum(blocks) else 0)


def write(path, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True, help="GitHub checkout or author kit")
    parser.add_argument("--data", type=Path, help="Optional author data directory with sources.json")
    parser.add_argument("--out", type=Path, required=True, help="New results directory")
    args = parser.parse_args()
    cohorts, joint, references = load_inputs(args.project.resolve(), args.data)
    cells_out, estimates, early_sensitivity = [], [], []
    for cohort, people in cohorts.items():
        cells = eligible_cells(people)
        parts = {key: cell_results(sites, joint) for key, sites in cells.items()}
        # Additional exploratory diagnostic, separate from the reference tests.
        if cohort in ("AADR", "combined"):
            early = [key for key in cells if key[1] in joint.WINDOWS["B1-3"]]
            for dropped in early:
                keep = [key for key in early if key != dropped]
                if not keep:
                    continue
                n = sum(len(g) for key in keep for g in cells[key].values())
                early_sensitivity.append(dict(
                    cohort=cohort, window="B1-3",
                    omitted_cell=f"{dropped[0]} B{dropped[1]}", men=n, cells=len(keep),
                    **summarize([parts[key] for key in keep])))
        for (country, period), sites in cells.items():
            cells_out.append(dict(cohort=cohort, country=country, period=f"B{period}",
                                  men=sum(map(len, sites.values())), sites=len(sites),
                                  **summarize([parts[country, period]])))
        for ref in references:
            if ref["cohort"] != cohort:
                continue
            window, omitted = ref["window"], ref["omitted_cell"]
            keys = [(c, p) for c, p in cells if p in joint.WINDOWS[window] and f"{c} B{p}" != omitted]
            n_men = sum(len(group) for k in keys for group in cells[k].values())
            n_sites = len({(k[0], s) for k in keys for s in cells[k]})
            if (n_men, n_sites, len(keys)) != tuple(int(ref[k]) for k in ("paired_men", "sites", "cells")):
                raise ValueError(f"Eligibility mismatch: {cohort} {window} {omitted}")
            summary = {}
            if keys:
                summary = summarize([parts[k] for k in keys])
                if not math.isclose(summary["observed_pp"], 100 * float(ref["estimate"]), abs_tol=1e-10):
                    raise ValueError(f"Estimate mismatch: {cohort} {window} {omitted}")
                if summary["p_perm"] != (float(ref["p_perm"]) if ref["p_perm"] else ""):
                    raise ValueError(f"Permutation p mismatch: {cohort} {window} {omitted}")
            estimates.append(dict(cohort=cohort, window=window, omitted_cell=omitted,
                                  men=n_men, sites=n_sites, cells=len(keys), **summary))
    args.out.mkdir(parents=True, exist_ok=False)
    write(args.out / "h3_null_means.csv", estimates)
    write(args.out / "h3_cell_means.csv", cells_out)
    write(args.out / "h3_early_leave_one_out.csv", early_sensitivity)
    print(f"Checked {len(estimates)} H3 comparisons and {len(cells_out)} cell estimates.")


if __name__ == "__main__":
    main()

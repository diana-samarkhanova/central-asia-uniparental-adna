"""Test the plan's H2 and H3 samples and retain their shared-sample sensitivity."""
import argparse
import csv
import json
import sys
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from analysis.lineage_rules import (
    MT8, NORTH, WINDOWS, jackknife_interval, percentile_interval, site_ratio_interval,
)
from analysis.statistical_utils import holm_pvalues
from analysis_extensions.planned_analysis.social.social import (
    collapse, load_cohorts, pair_counts, rng, save, site_counts,
)

DRAW_COUNT = 9999
RULES = {
    "CDNOQ": ("A/B/C/D/F/G/Y/Z", "C/D/N/O/Q"),
    "CDNO": ("A/B/C/D/F/G/Y/Z", "C/D/N/O (Q remains in denominator)"),
    "not_seen_macro": ("macro absent from early mtDNA dictionary", "macro absent from early Y dictionary"),
    "not_seen_subclade": ("stem absent from early mtDNA dictionary", "stem absent from early Y dictionary"),
    "macro_match": ("exact mtDNA macro match", "exact Y macro match"),
    "stem_match": ("exact mtDNA stem match", "exact Y stem match"),
}
OUTPUT = "h2_h3_joint.csv"
PLAN_OUTPUT = "plan_tests.csv"


def select_cells(people, periods, panel, kin):
    pairs = [r for r in people if r["country"] in NORTH and r["p"] in periods and r["sex"] == "M"
             and r["m"] and r["y"] and (panel == "macro" or (r["ms"] and r["ys"]))]
    if kin == "one_per_documented_family":
        pairs = collapse(pairs)
    # Select once, before considering either marker outcome or comparison.
    cells = {key: sites for key, sites in sorted(site_counts(pairs).items()) if len(sites) >= 2}
    return len(pairs), cells


def sign_test(site_differences, draws, generator):
    """Swap both binary outcomes for everyone at a site, including across periods."""
    differences = np.array([v for v in site_differences if v], dtype=int)
    if not len(differences):
        return "", 0, "all site differences are zero"
    observed = abs(differences.sum())
    if len(differences) <= 16:
        sums = np.array([0])
        for difference in differences:
            sums = np.concatenate((sums + difference, sums - difference))
        return np.mean(np.abs(sums) >= observed), len(sums), ""
    signs = generator.integers(0, 2, size=(draws, len(differences))) * 2 - 1
    extreme = np.count_nonzero(np.abs(signs @ differences) >= observed)
    return (extreme + 1) / (draws + 1), draws, ""


def paired_stats(counts, by_site, definition, dictionary_overlap, draws, interval_key=None):
    both, mt_only, y_only, neither = (counts[k] for k in ((1, 1), (1, 0), (0, 1), (0, 0)))
    out = dict(both=both, mt_only=mt_only, y_only=y_only, neither=neither,
               mt_hits=both + mt_only, y_hits=both + y_only, permutation="site_sign_flip")
    if by_site:
        blocks = tuple(tuple(by_site[key]) for key in sorted(by_site))
        differences, sizes = zip(*blocks)
        out.update(estimate=(y_only - mt_only) / sum(sizes), permutable_units=sum(v != 0 for v in differences))
        if len(blocks) >= 2:
            generator = rng(*interval_key) if interval_key else rng("joint-site-interval", blocks)
            out["ci_low"], out["ci_high"] = site_ratio_interval(differences, sizes, draws, generator)
        else:
            out["ci_reason"] = "only one site"
        if dictionary_overlap and definition.startswith("not_seen"):
            out.update(permutations=0, test_reason="early AADR observations overlap the reference dictionary")
        else:
            p, n, reason = sign_test(differences, draws, rng("joint-sign", blocks))
            out.update(p_perm=p, permutations=n, test_reason=reason)
    return out


def pair_weights(site_labels):
    """Weights that average sites within, and unordered site pairs between, a cell."""
    sites, counts = np.unique(site_labels, return_counts=True)
    sizes = dict(zip(sites, counts))
    n = len(site_labels)
    i, j = np.triu_indices(n, 1)
    same_site = np.array([site_labels[a] == site_labels[b] for a, b in zip(i, j)])
    n_sites = len(sites)
    within = np.zeros(len(i))
    between = np.zeros(len(i))
    for k, (a, b) in enumerate(zip(i, j)):
        na, nb = sizes[site_labels[a]], sizes[site_labels[b]]
        if same_site[k]:
            within[k] = 2.0 / (n_sites * na * (na - 1))
        else:
            between[k] = 2.0 / (n_sites * (n_sites - 1) * na * nb)
    return i, j, within, between


@lru_cache(maxsize=512)
def cell_structure(records, draws):
    # A record is (site, study, person, mt lineage, Y lineage). The permutation
    # moves whole records among fixed positions, keeping both markers together.
    site, study, person, mt, y = zip(*records)
    i, j, within, between = pair_weights(site)
    _, mt = np.unique(mt, return_inverse=True)
    _, y = np.unique(y, return_inverse=True)
    mt_same, y_same = mt[i] == mt[j], y[i] == y[j]
    estimates = np.array([within @ mt_same, between @ mt_same, within @ y_same, between @ y_same])
    observed = (estimates[2] - estimates[3]) - (estimates[0] - estimates[1])
    studies = defaultdict(list)
    for pos, name in enumerate(study):
        studies[name].append(pos)
    movable = [idx for idx in studies.values()
               if len({site[k] for k in idx}) > 1 and len({(mt[k], y[k]) for k in idx}) > 1]
    if not draws or not movable:
        return estimates, np.full(draws, observed), len(movable)

    generator = rng("joint-study-permutation", person)
    null = np.empty(draws)
    signed_weights = within - between
    for start in range(0, draws, 128):
        stop = min(start + 128, draws)
        order = np.tile(np.arange(len(records)), (stop - start, 1))
        for idx in movable:
            order[:, idx] = generator.permuted(order[:, idx], axis=1)
        a, b = order[:, i], order[:, j]
        matches = (y[a] == y[b]).astype(np.int8) - (mt[a] == mt[b])
        null[start:stop] = np.sum(matches * signed_weights, axis=1)
    return estimates, null, len(movable)


def structure_stats(cells, definition, draws):
    out = dict(permutation="paired_records_within_country_period_study")
    if not cells:
        return out
    mt, y = ("ms", "ys") if definition == "stem_match" else ("m", "y")
    data = {key: tuple(sorted((site, p["study"], p["id"], p[mt], p[y])
                              for site, people in sites.items() for p in people))
            for key, sites in cells.items()}
    parts = [cell_structure(rows, draws) for rows in data.values()]
    mt_w, mt_b, y_w, y_b = np.mean([part[0] for part in parts], axis=0)
    delta = (y_w - y_b) - (mt_w - mt_b)
    null = np.mean([part[1] for part in parts], axis=0)
    movable = sum(part[2] for part in parts)
    out.update(estimate=delta, mt_within=mt_w, mt_between=mt_b, y_within=y_w, y_between=y_b,
               permutable_units=movable, permutations=draws if movable else 0)
    tol = 1e-12
    if not movable:
        out["test_reason"] = "no publication block can exchange different marker pairs across sites"
    elif np.max(np.abs(null - delta)) <= tol:
        out["test_reason"] = "contrast invariant in all sampled permutations"
    else:
        tail = min(np.count_nonzero(null <= delta + tol), np.count_nonzero(null >= delta - tol))
        out["p_perm"] = min(1.0, 2 * (tail + 1) / (draws + 1))

    if any(len(sites) < 3 for sites in cells.values()):
        out["ci_reason"] = "at least one cell loses its between-site comparison after a site deletion"
    else:
        omissions = []
        site_keys = sorted({(country, site) for (country, _), sites in cells.items() for site in sites})
        for omitted in site_keys:
            values = []
            for (country, _), rows in data.items():
                retained = tuple(r for r in rows if (country, r[0]) != omitted)
                mw, mb, yw, yb = cell_structure(retained, 0)[0]
                values.append((yw - yb) - (mw - mb))
            omissions.append(np.mean(values))
        out["ci_low"], out["ci_high"] = jackknife_interval(delta, omissions)
    return out


FIELDS = ("cohort kin region window panel hypothesis definition mt_definition y_definition "
          "pairs_before_site_filter paired_men sites cells both mt_only y_only neither mt_hits y_hits "
          "mt_within mt_between y_within y_between estimate ci_low ci_high permutation "
          "permutable_units permutations p_perm p_holm ci_reason test_reason").split()

PLAN_FIELDS = ("cohort kin hypothesis window definition omitted_cell paired_men sites cells "
               "both mt_only y_only neither mt_hits y_hits mt_within mt_between y_within y_between "
               "early_n late_n early_sum late_sum early_sites late_sites shared_sites valid_draws "
               "estimate ci_low ci_high permutation permutable_units permutations p_perm ci_reason test_reason").split()


def window_change(early, late, draws, generator):
    """Resample the union of sites once, carrying both windows through each draw."""
    keys = sorted(early.keys() | late.keys())
    out = dict(early_sites=len(early), late_sites=len(late), sites=len(keys),
               shared_sites=len(early.keys() & late.keys()))
    if not early or not late:
        return dict(out, ci_reason="one window has no eligible observations")
    counts = np.array([(*early.get(k, (0, 0)), *late.get(k, (0, 0))) for k in keys])
    a, n, b, m = counts.sum(axis=0)
    out.update(early_sum=a, early_n=n, late_sum=b, late_n=m, estimate=b / m - a / n)
    if min(len(early), len(late)) < 5:
        return dict(out, ci_reason="interval withheld: fewer than five sites in one window")
    weights = generator.multinomial(len(keys), np.full(len(keys), 1 / len(keys)), size=draws)
    a, n, b, m = (weights @ counts).T
    valid = (n > 0) & (m > 0)
    out["valid_draws"] = valid.sum()
    if valid.any():
        out["ci_low"], out["ci_high"] = percentile_interval(b[valid] / m[valid] - a[valid] / n[valid])
    else:
        out["ci_reason"] = "no draw represented both windows"
    return out


def plan_row(name, hypothesis, window, definition, **values):
    row = dict.fromkeys(PLAN_FIELDS, "")
    row.update(cohort=name, kin="all_pairs", hypothesis=hypothesis,
               window=window, definition=definition, **values)
    return row


def structure_row(name, window, cells, draws, omitted=""):
    sites = {(country, site) for (country, _), blocks in cells.items() for site in blocks}
    n = sum(len(members) for blocks in cells.values() for members in blocks.values())
    outcome = structure_stats(cells, "macro_match", draws)
    if not cells:
        outcome.update(test_reason="no country-period with two sites of two paired men")
    return plan_row(name, "H3", window, "macro_match", omitted_cell=omitted,
                    paired_men=n, sites=len(sites), cells=len(cells), **outcome)


def plan_rows(cohorts, draws=DRAW_COUNT):
    """Keep the paired-frequency and site-structure eligibility rules distinct."""
    rows = []
    for name, people in cohorts.items():
        northern = [r for r in people if r["country"] in NORTH and r["m"]]
        mt_sites = {p: defaultdict(lambda: [0, 0]) for p in (3, 4)}
        for r in northern:
            if r["p"] in mt_sites:
                totals = mt_sites[r["p"]][r["country"], r["site"]]
                totals[0] += int(r["m"] in MT8)
                totals[1] += 1
        difference = window_change(mt_sites[3], mt_sites[4], draws, rng("H1-change", name))
        rows.append(plan_row(name, "H1", "B4-B3", "MT8", **difference))

        men = [r for r in people if r["sex"] == "M" and r["m"] and r["y"]]
        for definition in ("CDNOQ", "CDNO"):
            totals = {}
            for window in ("B1-3", "B4-8"):
                pairs = [r for r in men if r["country"] in NORTH and r["p"] in WINDOWS[window]]
                counts, totals[window] = pair_counts(pairs, definition, {})
                result = paired_stats(counts, totals[window], definition, False, draws, (name, window))
                rows.append(plan_row(name, "H2", window, definition, paired_men=len(pairs),
                                     sites=len(totals[window]), **result))
            change = window_change(totals["B1-3"], totals["B4-8"], draws, rng("H2-change", name))
            rows.append(plan_row(name, "H2", "change", definition, **change))

        cells = {key: sites for key, sites in sorted(site_counts(men).items()) if len(sites) >= 2}
        for window in ("all", "B1-3", "B4-8"):
            selected = {key: sites for key, sites in cells.items() if key[1] in WINDOWS[window]}
            rows.append(structure_row(name, window, selected, draws))
        if name == "AADR":
            for omitted in cells:
                retained = {key: sites for key, sites in cells.items() if key != omitted}
                rows.append(structure_row(name, "all", retained, draws, f"{omitted[0]} B{omitted[1]}"))
    return rows


def joint_rows(cohorts, baseline_only, draws=DRAW_COUNT):
    early = [r for r in cohorts["AADR"] if r["country"] in NORTH and r["p"] <= 3]
    early_ids = {r["id"] for r in early}
    dictionary = {marker: {r[marker] for r in early if r[marker] and (marker.startswith("m") or r["sex"] == "M")}
                  for marker in ("m", "y", "ms", "ys")}
    rows = []
    for name, people in cohorts.items():
        for kin in (("all_pairs",) if baseline_only else ("all_pairs", "one_per_documented_family")):
            for window, periods in WINDOWS.items():
                for panel in ("macro", "stem"):
                    n, cells = select_cells(people, periods, panel, kin)
                    selected = [r for sites in cells.values() for members in sites.values() for r in members]
                    overlap = any(r["id"] in early_ids for r in selected)
                    sample = dict(cohort=name, kin=kin, region="Kazakhstan+Kyrgyzstan", window=window, panel=panel,
                                  pairs_before_site_filter=n, paired_men=len(selected), cells=len(cells),
                                  sites=len({(c, site) for (c, _), sites in cells.items() for site in sites}))
                    for definition, (mt_text, y_text) in RULES.items():
                        if panel == "macro" and definition in ("not_seen_subclade", "stem_match"):
                            continue
                        row = dict.fromkeys(FIELDS, "")
                        row.update(sample, definition=definition, mt_definition=mt_text, y_definition=y_text)
                        if definition.endswith("_match"):
                            row.update(structure_stats(cells, definition, draws), hypothesis="H3")
                        else:
                            counts, totals = pair_counts(selected, definition, dictionary)
                            row.update(paired_stats(counts, totals, definition, overlap, draws), hypothesis="H2")
                        if not cells:
                            row.update(permutable_units=0, permutations=0,
                                       test_reason="no country-period with two sites of two jointly eligible men",
                                       ci_reason="no eligible cell")
                        rows.append(row)
    focal = [r for r in rows if r["cohort"] == "AADR" and r["panel"] == "macro" and r["kin"] == "all_pairs"
             and r["window"] == "B4-8" and r["definition"] in ("CDNOQ", "macro_match")]
    if len(focal) != 2:
        raise ValueError("Expected the two focal H2/H3 comparisons")
    for row, p in zip(focal, holm_pvalues([r["p_perm"] if r["p_perm"] != "" else np.nan for r in focal])):
        row["p_holm"] = p if np.isfinite(p) else ""
    return rows


def check_result(path, baseline_only):
    sys.path.insert(0, str(ROOT / "analysis"))
    from reproduce import compare_csv
    with TemporaryDirectory() as tmp:
        reference = HERE / "results" / path.name
        if baseline_only:
            with reference.open(encoding="utf-8", newline="") as handle:
                rows = [r for r in csv.DictReader(handle) if r["cohort"] == "AADR" and r["kin"] == "all_pairs"]
            reference = Path(tmp) / OUTPUT
            save(reference, rows)
        result = compare_csv(reference, path, atol=1e-8, rtol=1e-8)
        if result["status"] != "match":
            raise ValueError(result)
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=ROOT)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--private-data-dir", type=Path, help="Directory containing sources.json")
    parser.add_argument("--check", action="store_true", help="Compare every output cell against its stored reference")
    args = parser.parse_args()
    args.baseline_only = args.private_data_dir is None
    args.kin_edges = None
    if args.private_data_dir:
        with (args.private_data_dir / "sources.json").open(encoding="utf-8-sig") as stream:
            paths = json.load(stream)
        for key in ("catalogue", "janno", "kin_edges", "extra", "status"):
            setattr(args, key, args.private_data_dir / paths[key])
    path = args.out.resolve() / OUTPUT
    plan_path = path.with_name(PLAN_OUTPUT)
    if path.is_relative_to(ROOT) or path.exists() or plan_path.exists():
        parser.error("Choose an output directory outside the repository with no existing output tables.")
    cohorts = load_cohorts(args)
    planned = plan_rows(cohorts)
    rows = joint_rows(cohorts, args.baseline_only)
    args.out.mkdir(parents=True, exist_ok=True)
    save(plan_path, planned)
    save(path, rows)
    if args.check:
        for table in (plan_path, path):
            result = check_result(table, args.baseline_only)
            print(f"Compared {result['rows']} rows of {table.name}.")


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "analysis_extensions/source_lineages"))
    from runtime import run_analysis
    run_analysis(main, __file__)

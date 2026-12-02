"""Compare mtDNA and Y lineages in the same men and measure agreement within sites."""
import argparse
import csv
import hashlib
import itertools
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import t

NORTH = {"Kazakhstan", "Kyrgyzstan"}
MT8 = set("ABCDFGYZ")
Y5 = set("CDNOQ")
WINDOWS = {
    **{f"B{i}": {i} for i in range(1, 9)},
    "B1-3": {1, 2, 3},
    "B4-8": set(range(4, 9)),
    "B6-8": {6, 7, 8},
    "all": set(range(1, 9)),
}
MISSING = {"", "..", "n/a", "na", "low.cov"}


def read(path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def save(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


class Families:
    """Connected components of reported first- and second-degree relatives and duplicate IDs."""

    def __init__(self):
        self.parents = {}

    def root(self, k):
        if k not in self.parents:
            self.parents[k] = k
        p = self.parents[k]
        if p != k:
            self.parents[k] = self.root(p)
        return self.parents[k]

    def join(self, a, b):
        x, y = sorted([self.root(a), self.root(b)])
        self.parents[y] = x


def details(r, mt, y, msub, ysub):
    """Record a lineage at each depth for which the call is classifiable."""
    r["m"] = mt if re.fullmatch(r"HV|[A-Z]", mt) else ""
    r["y"] = y if re.fullmatch(r"[A-T]", y) and y not in {"F", "K", "P"} else ""
    r["ms"] = msub if r["m"] and re.fullmatch(r"(?:HV|[A-Z])[0-9]+", msub) else ""
    r["ys"] = ysub if r["y"] and re.fullmatch(r"[A-T][0-9]+[a-z]", ysub) else ""
    return r


def load_cohorts(args):
    src = args.repo / "analysis_extensions/source_lineages"
    sys.path.insert(0, str(src))
    from build import mt_levels, y_levels
    site_keys = {
        "Koken": "Koken", "Boz-Barmak": "SITE0103", "Berel": "SITE0011", "Birlik": "SITE0014",
        "Akbeit I": "SITE0003", "Serekty": "SITE0082", "Issyk": "SITE0032",
        "Eleke Sazy": "SITE0024", "Koktubek II": "Koktubek",
    }
    lineages = read(src / "results/source_lineages.csv")
    catalogue = {} if args.baseline_only else {r["individual_id"]: r for r in read(args.catalogue)}
    if not args.baseline_only and (len(catalogue) != 489 or set(catalogue) != {r["individual_id"] for r in lineages}):
        raise ValueError("Expected dated AADR catalogue with 489 matching identifiers")
    relations = [] if args.baseline_only else read(args.janno, "\t")
    panels = {} if args.baseline_only else {
        r["matched_id"]: {"A": "elite", "B": "nonelite"}[r["panel"]] for r in read(args.status)
    }
    families = Families()
    for person_id, row in catalogue.items():
        families.join(person_id, row["kin_component_2d"] or person_id)
    for row in relations:
        degrees = row["Relation_Degree"].split(";")
        relatives = row["Relation_To"].split(";")
        for relative, degree in zip(relatives, degrees, strict=True):
            if degree in {"first", "second"} and relative not in MISSING:
                families.join(row["Poseidon_ID"], relative)
    if args.kin_edges:
        for edge in read(args.kin_edges):
            if edge["degree"] in {"1", "2", "identical"}:
                families.join(edge["id1"], edge["id2"])

    base = []
    for row in lineages:
        person_id = row["individual_id"]
        person = dict(
            id=person_id, country=row["country"], p=int(row["analysis_bin"][1]),
            site=row["site_key"], sex=row["molecular_sex"], study=row["publication"],
            status=panels.get(person_id, ""), dup="", family=families.root(person_id),
        )
        base.append(details(person, row["mt_macro"], row["y_macro"], row["mt_subclade"], row["y_subclade"]))
    if args.baseline_only:
        return {"AADR": base}

    recovered = {
        r["individual_id"]: r for r in read(src / "results/mt_publication_crosswalk.csv")
        if r["primary_sensitivity_eligible"].lower() == "true"
    }
    berel = {r["source_id"]: r for r in read(args.extra / "berel_published_updates.csv")}

    def yparse(call):
        token = re.split(r"[ (]", call.strip(), maxsplit=1)[0]
        # A bare terminal SNP retains only its published macro category.
        return y_levels(token, token)[:2]

    corrected = []
    for original in base:
        person = original.copy()
        person_id = person["id"]
        mt, mt_sub = person["m"], person["ms"]
        y, y_sub = person["y"], person["ys"]
        if person_id in recovered:
            mt, mt_sub, _ = mt_levels(recovered[person_id]["mt_publication_reported"])
        if person_id in berel:
            person["sex"] = berel[person_id]["sex"]
            y, y_sub = yparse(berel[person_id]["y_call"])
        corrected.append(details(person, mt, y, mt_sub, y_sub))

    added = []
    for row in read(args.extra / "additional_marker_records.csv"):
        person_id = row["source_id"]
        date = float(row["year_center"])
        period = 1 + sum(date >= bound for bound in (-2500, -1800, -900, -200, 301, 651, 1001))
        mt, mt_sub, _ = mt_levels(row["mt_call"])
        y, y_sub = yparse(row["y_call"])
        person = dict(
            id=person_id, country=row["country"], p=period, site=site_keys.get(row["site"], row["site"]),
            sex=row["sex"], study=row["publication"], status=panels.get(person_id, ""),
            dup=row["possible_aadr_duplicate"],
        )
        added.append(details(person, mt, y, mt_sub, y_sub))
    for person in base + corrected + added:
        person["family"] = families.root(person["id"])
    if len(added) != 65 or len({r["id"] for r in base + added}) != 554:
        raise ValueError("Expected 65 external records with nonoverlapping IDs")
    unique_added = [r for r in added if not r["dup"]]
    return {
        "AADR": base, "same_people_recovered": corrected,
        "external_only": added, "external_minus_overlap": unique_added,
        "combined": corrected + added, "combined_minus_overlap": corrected + unique_added,
    }


def rng(*args):
    seed = int.from_bytes(hashlib.sha256(("stage5-social:" + repr(args)).encode()).digest()[:8], "big")
    return np.random.default_rng(seed)


def paired(dictionary, cohorts, draws):
    """Estimate the difference in marker frequencies (Y minus mtDNA) among paired men."""
    output = []
    for cohort, people in cohorts.items():
        men = [r for r in people if r["country"] in NORTH and r["sex"] == "M"]
        for window, periods in WINDOWS.items():
            subset = [r for r in men if r["p"] in periods]
            for comparison in ("CDNOQ", "CDNO", "not_seen_macro", "not_seen_subclade"):
                mt, y = ("ms", "ys") if comparison == "not_seen_subclade" else ("m", "y")
                pairs = [r for r in subset if r[mt] and r[y]]
                counts = Counter()
                site_totals = defaultdict(lambda: np.zeros(2, dtype=int))
                for person in pairs:
                    if comparison.startswith("not_seen"):
                        mt_hit = person[mt] not in dictionary[mt]
                        y_hit = person[y] not in dictionary[y]
                    else:
                        mt_hit = person[mt] in MT8
                        y_hit = person[y] in set(comparison)
                    counts[mt_hit, y_hit] += 1
                    site = person["country"], person["site"]
                    site_totals[site] += (int(y_hit) - int(mt_hit), 1)

                n_sites = len(site_totals)
                ci_low = ci_high = reason = ""
                if n_sites >= 2:
                    # Draw whole sites so each man's two calls stay paired and site sizes are retained.
                    values = np.asarray([site_totals[site] for site in sorted(site_totals)])
                    weights = rng(cohort, window).multinomial(
                        n_sites, np.full(n_sites, 1 / n_sites), size=draws
                    )
                    totals = weights @ values
                    ci_low, ci_high = np.quantile(
                        totals[:, 0] / totals[:, 1], [0.025, 0.975], method="linear"
                    )
                elif n_sites == 1:
                    reason = "one site; interval unavailable"
                else:
                    reason = "no classifiable pairs"

                both = counts[True, True]
                mt_only = counts[True, False]
                y_only = counts[False, True]
                output.append(dict(
                    cohort=cohort, window=window, comparison=comparison,
                    eligible_male_records=len(subset), paired_men=len(pairs), sites=n_sites,
                    both=both, mt_only=mt_only, y_only=y_only, neither=counts[False, False],
                    mt_hits=both + mt_only, y_hits=both + y_only,
                    delta=(y_only - mt_only) / len(pairs) if pairs else "",
                    ci_low=ci_low, ci_high=ci_high, reason=reason,
                ))
    return output


def site_counts(people):
    by_stratum = defaultdict(lambda: defaultdict(list))
    for person in people:
        by_stratum[person["country"], person["p"]][person["site"]].append(person)
    return {
        key: {site: members for site, members in sites.items() if len(members) >= 2}
        for key, sites in by_stratum.items()
    }


def stratum(blocks):
    """Average match probabilities across sites and across unordered pairs of sites."""
    sites = list(blocks.values())
    sizes = np.array([len(site) for site in sites])
    stats = []
    for marker in ("m", "y"):
        counts = [Counter(person[marker] for person in site) for site in sites]
        within = []
        for size, lineages in zip(sizes, counts):
            matching = sum(count * (count - 1) for count in lineages.values())
            within.append(matching / (size * (size - 1)))
        between = []
        for left, right in itertools.combinations(range(len(sites)), 2):
            matching = sum(count * counts[right][lineage] for lineage, count in counts[left].items())
            between.append(matching / (sizes[left] * sizes[right]))
        stats.extend([np.mean(within), np.mean(between)])
    return np.array(stats)


def collapse(rows):
    """Keep the lowest sorted individual ID in each documented family component."""
    kept = {}
    for row in sorted(rows, key=lambda person: person["id"]):
        kept.setdefault(row["family"], row)
    return list(kept.values())


def summarize(groups):
    mt_within, mt_between, y_within, y_between = np.mean(
        [stratum(sites) for sites in groups], axis=0
    )
    mt_excess = mt_within - mt_between
    y_excess = y_within - y_between
    return [
        mt_within, mt_between, y_within, y_between, mt_excess, y_excess,
        y_excess - mt_within + mt_between,
    ]


def leave_one_site_out(groups, site_keys):
    """Remove a site in every period in which it occurs, then recompute the contrast."""
    results = []
    for position, omitted in enumerate(site_keys, start=1):
        remaining = []
        for country, sites in groups:
            retained = {
                site: men for site, men in sites.items() if (country, site) != omitted
            }
            if len(retained) >= 2:
                remaining.append(retained)
        if remaining:
            results.append(dict(
                omitted_site_ordinal=position, cells_remaining=len(remaining),
                delta_excess=summarize(remaining)[-1],
                all_cells_retained=int(len(remaining) == len(groups)),
            ))
    return results


def structure(cohorts, baseline_only):
    report = []
    strata_report = []
    deletion = []
    statuses = ("all",) if baseline_only else ("all", "elite", "nonelite")
    kin_filters = ("all_pairs",) if baseline_only else ("all_pairs", "one_per_documented_family")
    for cohort, people in cohorts.items():
        pairs = [r for r in people if r["m"] and r["y"] and r["sex"] == "M"]
        for status in statuses:
            filtered = [r for r in pairs if status == "all" or r["status"] == status]
            for kin in kin_filters:
                data = filtered if kin == "all_pairs" else collapse(filtered)
                cells = site_counts(data)
                sample = dict(cohort=cohort, status=status, kin=kin)
                for (country, period), sites in sorted(cells.items()):
                    if len(sites) < 2:
                        continue
                    mt_w, mt_b, y_w, y_b, _, _, delta = summarize([sites])
                    strata_report.append(dict(
                        **sample, country=country, period=f"B{period}", sites=len(sites),
                        men=sum(map(len, sites.values())), mt_within=mt_w, mt_between=mt_b,
                        y_within=y_w, y_between=y_b, delta_excess=delta,
                    ))
                for window, periods in WINDOWS.items():
                    pairs_in_window = sum(r["p"] in periods for r in data)
                    for min_sites in (2, 3):
                        groups = [
                            (country, sites) for (country, period), sites in cells.items()
                            if period in periods and len(sites) >= min_sites
                        ]
                        site_keys = sorted({(country, site) for country, sites in groups for site in sites})
                        n_sites = len(site_keys)
                        n_men = sum(len(men) for _, sites in groups for men in sites.values())
                        values = summarize([sites for _, sites in groups]) if groups else [""] * 7
                        mt_w, mt_b, y_w, y_b, mt_excess, y_excess, delta = values
                        selection = dict(**sample, window=window, min_sites_per_cell=min_sites)
                        omissions = leave_one_site_out(groups, site_keys)
                        deletion.extend(dict(**selection, **row) for row in omissions)
                        removed = [row["delta_excess"] for row in omissions]

                        # Starting with three sites per cell keeps each stratum estimable after deletion.
                        ci_low = ci_high = ""
                        if min_sites == 3 and len(removed) == n_sites >= 3:
                            estimates = np.array(removed)
                            se = np.sqrt((n_sites - 1) / n_sites * np.sum((estimates - estimates.mean()) ** 2))
                            margin = t.ppf(0.975, n_sites - 1) * se
                            ci_low, ci_high = delta - margin, delta + margin
                        reason = ""
                        if not groups:
                            reason = "no cell with sufficient sites each containing two paired men"
                        elif not removed:
                            reason = "no cell remains eligible after omitting a site"
                        elif min_sites == 2:
                            reason = "point and leave-one-site range; CI on stable cells separately"
                        report.append(dict(
                            **selection, available_pairs_in_window=pairs_in_window,
                            eligible_cells=len(groups), eligible_sites=n_sites, eligible_men=n_men,
                            mt_within=mt_w, mt_between=mt_b, y_within=y_w, y_between=y_b,
                            mt_excess=mt_excess, y_excess=y_excess, delta_excess=delta,
                            jackknife_low=ci_low, jackknife_high=ci_high,
                            leave1_low=min(removed) if removed else "",
                            leave1_high=max(removed) if removed else "", reason=reason,
                        ))
    return report, strata_report, deletion


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("repo", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    parser.add_argument("--baseline-only", action="store_true",
                        help="AADR only, unrestricted pairs and all social statuses")
    for arg in ("catalogue", "extra", "janno", "status", "kin-edges"):
        parser.add_argument("--" + arg, type=Path)
    parser.add_argument("--draws", type=int, default=9999)
    args = parser.parse_args()
    if not args.baseline_only and not all((args.catalogue, args.extra, args.janno, args.status, args.kin_edges)):
        parser.error("The full run requires the catalogue, extra, janno, status and kin-edges inputs")
    args.out.mkdir(exist_ok=True, parents=True)
    cohorts = load_cohorts(args)

    # Use the same B1–B3 AADR reference for all comparisons, including the external series.
    early = [r for r in cohorts["AADR"] if r["p"] <= 3 and r["country"] in NORTH]
    reference = {}
    reference_rows = []
    for marker in ("m", "y", "ms", "ys"):
        counts = Counter(
            r[marker] for r in early if r[marker] and (marker.startswith("m") or r["sex"] == "M")
        )
        reference[marker] = set(counts)
        denominator = sum(counts.values())
        for lineage, carriers in sorted(counts.items()):
            reference_rows.append(dict(
                marker_depth=marker, lineage=lineage, carriers=carriers, denominator=denominator,
            ))
    save(args.out / "early_reference_dictionary.csv", reference_rows)
    save(args.out / "h2_paired.csv", paired(reference, cohorts, args.draws))
    summary, strata, omissions = structure(cohorts, args.baseline_only)
    save(args.out / "h3_structure.csv", summary)
    save(args.out / "h3_strata.csv", strata)
    save(args.out / "h3_omit_site.csv", omissions)

    support = []
    for name, cohort in cohorts.items():
        for window, periods in WINDOWS.items():
            for region in ("KZ_KG", "five_countries"):
                rows = [
                    r for r in cohort if r["p"] in periods
                    and (region == "five_countries" or r["country"] in NORTH)
                ]
                mt = [r for r in rows if r["m"]]
                men = [r for r in rows if r["sex"] == "M"]
                support.append(dict(
                    cohort=name, region=region, window=window, records=len(rows),
                    countries=len({r["country"] for r in rows}),
                    sites=len({(r["country"], r["site"]) for r in rows}),
                    mt_calls=len(mt), mt8=sum(r["m"] in MT8 for r in mt),
                    y_calls=sum(bool(r["y"]) for r in men),
                    mt_classifiable_sub=sum(bool(r["ms"]) for r in mt),
                    y_classifiable_sub=sum(bool(r["ys"]) for r in men),
                ))
    save(args.out / "cohort_support.csv", support)


if __name__ == "__main__":
    main()

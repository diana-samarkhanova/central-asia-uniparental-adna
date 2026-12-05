"""Post hoc Eleke Sazy site-coding checks, combined cohort only.

Run with Python 3.10+ and NumPy: python eleke_sensitivity.py --tables tables --out results
Uses supplement CSV files directly. The Monte Carlo streams match the plan tests
(9,999 draws, publication-constrained within-cell permutations).
No other site codes, dates, coordinates, calls or inclusion rules are varied.
The reference and alternative site definitions use identical random streams.
"""
from collections import defaultdict, Counter
from functools import lru_cache
from pathlib import Path
import argparse
import csv
import sys
import math
import re

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis_extensions.planned_analysis.social.social import rng

DRAWS = 9999
SITE_CODES = {"Boz-Barmak": "SITE0103", "Berel": "SITE0011", "Birlik": "SITE0014",
              "Akbeit I": "SITE0003", "Serekty": "SITE0082", "Issyk": "SITE0032",
              "Eleke Sazy": "SITE0024", "Koktubek II": "Koktubek"}


def read(tables, stem):
    with (tables / (stem + ".csv")).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def men(tables, scenario):
    updates = {r["individual_id"]: r["mt_macro"] for r in read(tables, "S5_mt_updates")
               if r["primary_sensitivity_eligible"].lower() == "true"}
    berel = {r["source_id"]: r for r in read(tables, "S5_Berel_updates")}
    extra_info = {r["source_id"]: r for r in read(tables, "S5_individuals_private")
                  if r["status"] in {"addition", "possible_same_burial"}}
    base, extra = read(tables, "S1_people"), read(tables, "S5_added_records")
    ids = {r["individual_id"] for r in base}
    if (len(ids) != len(base) or not updates or not updates.keys() <= ids
            or not berel.keys() <= ids or len(extra) != len(extra_info)
            or {r["source_id"] for r in extra} != extra_info.keys()):
        raise ValueError("The source identifiers in S1 and S5 do not agree")
    rows = []
    for r in base:
        key = r["individual_id"]
        sex, y = r["molecular_sex"], r["y_macro"]
        if key in berel:
            sex, y = berel[key]["sex"], berel[key]["y_call"][:1]
        m = updates.get(key, r["mt_macro"])
        if sex == "M" and m and y not in ("", "Basal/unresolved", "F", "K", "P"):
            rows.append((r["country"], int(r["analysis_bin"][1]), r["site_key"],
                         r["publication"], key, m, y))
    sectors = Counter()
    for r in extra:
        key = r["source_id"]
        site = SITE_CODES.get(r["site"], r["site"])
        info = extra_info[key]
        if site == "SITE0024":
            sector = re.match(r"Eleke Sazy ([24])\b", info["skeletal_id"])
            if not sector:
                raise ValueError(f"Unresolved sector for {key}")
            sectors[sector[1]] += 1
            if scenario == "by_source":
                site = "SITE0024_Ghalichi"
            elif scenario == "by_sector" and sector[1] == "4":
                site = "SITE0024_4"
        if r["sex"] != "M" or not r["mt_call"] or not r["y_call"]:
            continue
        # The added series has named HV and single-letter mt roots; K2 and P1
        # are excluded by the project's Y eligibility rules.
        m = "HV" if r["mt_call"].startswith("HV") else r["mt_call"][0]
        y = r["y_call"][0]
        if y not in {"F", "K", "P"}:
            rows.append((r["country"], int(info["period"][1]), site, r["publication"], key, m, y))
    if sectors != {"2": 6, "4": 4}:
        raise ValueError("Eleke Sazy source labels have changed")
    return rows


def output(scenario, h, window, definition, n, sites, estimate, lo="", hi="", p="", cells="", null=""):
    def pp(x):
        return 100 * x if x != "" else ""
    return dict(scenario=scenario, hypothesis=h, window=window, definition=definition,
                paired_men=n, sites=sites, cells=cells, estimate=estimate, ci_low=lo, ci_high=hi,
                p_perm=p, expected_exact_pp=pp(null), estimate_pp=pp(estimate),
                ci_low_pp=pp(lo), ci_high_pp=pp(hi))


def h2(rows, scenario):
    for definition in ("CDNOQ", "CDNO"):
        sites = [defaultdict(lambda: [0, 0]), defaultdict(lambda: [0, 0])]
        point = []
        for country, period, site, _, _, m, y in rows:
            if country in ("Kazakhstan", "Kyrgyzstan"):
                block = sites[int(period >= 4)][country, site]
                block[0] += int(y in set(definition)) - int(m in set("ABCDFGYZ"))
                block[1] += 1
        for window, tally in zip(("B1-3", "B4-8"), sites):
            blocks = tuple(tuple(tally[k]) for k in sorted(tally))
            totals = np.array(blocks)
            s, n = totals.sum(axis=0)
            point.append(s/n)
            k = len(blocks)
            weights = rng("combined", window).multinomial(k, np.full(k, 1/k), DRAWS)
            nums, dens = (weights @ totals).T
            lo, hi = np.quantile(nums / dens, [.025, .975])
            d = totals[totals[:, 0] != 0, 0]
            if len(d) <= 16:
                sums = np.array([0])
                for value in d:
                    sums = np.concatenate((sums + value, sums - value))
                p = np.mean(np.abs(sums) >= abs(s))
            else:
                signs = rng("joint-sign", blocks).integers(0, 2, (DRAWS, len(d))) * 2 - 1
                p = (np.count_nonzero(np.abs(signs @ d) >= abs(s)) + 1) / (DRAWS + 1)
            yield output(scenario, "H2", window, definition, n, k, s/n, lo, hi, p)
        keys = sorted(set(sites[0]) | set(sites[1]))
        k = len(keys)
        arr = np.array([(*sites[0].get(i, (0, 0)), *sites[1].get(i, (0, 0))) for i in keys])
        weights = rng("H2-change", "combined").multinomial(k, np.full(k, 1/k), DRAWS)
        a, n, b, m = (weights @ arr).T
        use = (n > 0) & (m > 0)
        lo, hi = np.quantile(b[use]/m[use] - a[use]/n[use], [.025, .975])
        yield output(scenario, "H2", "change", definition, "", k, point[1] - point[0], lo, hi)


@lru_cache(None)
def cell(records):
    site, study, person, mt, y = zip(*records)
    m = np.unique(mt, return_inverse=True)[1]
    y = np.unique(y, return_inverse=True)[1]
    size = Counter(site)
    nsites = len(size)
    i, j = np.triu_indices(len(records), 1)
    weights = []
    for a, b in zip(i, j):
        n, k = size[site[a]], size[site[b]]
        weights.append(2/(nsites*n*(n-1)) if site[a] == site[b]
                       else -2/(nsites*(nsites-1)*n*k))
    weights = np.array(weights)
    diff = (y[:, None] == y).astype(int) - (m[:, None] == m)
    observed = diff[i, j] @ weights
    # Exact conditional mean for two draws from the same publication
    # (without replacement), or two independent publication blocks.
    groups = defaultdict(list)
    for idx, name in enumerate(study):
        groups[name].append(idx)
    expected = {}
    for a, g in groups.items():
        for b, h in groups.items():
            den = len(g) * (len(h) - int(a == b))
            if den:
                expected[a, b] = diff[np.ix_(g, h)].sum() / den
    mu = np.array([expected[study[a], study[b]] for a, b in zip(i, j)]) @ weights
    movable = [g for g in groups.values() if len({site[k] for k in g}) > 1
               and len({(m[k], y[k]) for k in g}) > 1]
    generator = rng("joint-study-permutation", person)
    null = np.empty(DRAWS)
    for start in range(0, DRAWS, 128):
        end = min(start + 128, DRAWS)
        order = np.tile(np.arange(len(records)), (end - start, 1))
        for g in movable:
            order[:, g] = generator.permuted(order[:, g], axis=1)
        null[start:end] = np.sum(diff[order[:, i], order[:, j]] * weights, axis=1)
    return observed, mu, null


def h3(rows, scenario):
    strata = defaultdict(lambda: defaultdict(list))
    for country, period, site, study, person, m, y in rows:
        strata[country, period][site].append((site, study, person, m, y))
    groups = {}
    for key, sites in sorted(strata.items()):
        retained = [g for g in sites.values() if len(g) >= 2]
        if len(retained) >= 2:
            groups[key] = tuple(sorted(r for g in retained for r in g))
    for window, periods in [("all", range(1, 9)), ("B1-3", range(1, 4)), ("B4-8", range(4, 9))]:
        selected = {k: g for k, g in groups.items() if k[1] in periods}
        obs, exact, sims = zip(*(cell(g) for g in selected.values()))
        estimate, mu, null = np.mean(obs), np.mean(exact), np.mean(sims, axis=0)
        tail = min(np.count_nonzero(null <= estimate + 1e-12), np.count_nonzero(null >= estimate - 1e-12))
        p = min(1., 2*(tail+1)/(DRAWS+1))
        sites = {(k[0], r[0]) for k, g in selected.items() for r in g}
        yield output(scenario, "H3", window, "macro_match", sum(map(len, selected.values())),
                     len(sites), estimate, p=p, cells=len(selected), null=mu)


def check(tables, out):
    baseline = {(r["hypothesis"], r["window"], r["definition"]): r for r in read(tables, "plan_tests")
                if r["cohort"] == "combined" and not r["omitted_cell"]}
    exact = {r["window"]: r for r in read(tables, "h3_null_means")
             if r["cohort"] == "combined" and not r["omitted_cell"]}
    for r in out:
        if r["scenario"] != "merged":
            continue
        ref = baseline[r["hypothesis"], r["window"], r["definition"]]
        for field in ["paired_men", "sites", "cells", "estimate", "ci_low", "ci_high", "p_perm", "expected_exact_pp"]:
            x = r[field]
            y = exact[r["window"]][field] if field == "expected_exact_pp" and r["hypothesis"] == "H3" else ref.get(field, "")
            if x == y == "":
                continue
            if x == "" or y == "" or not math.isclose(float(x), float(y), rel_tol=0., abs_tol=1e-10):
                raise ValueError(f"Baseline mismatch for {r['window']}, {field}: {x} vs {y}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tables", type=Path, default=Path("tables"))
    ap.add_argument("--out", type=Path, default=Path("results"))
    args = ap.parse_args()
    out = []
    for scenario in ["merged", "by_source", "by_sector"]:
        people = men(args.tables, scenario)
        out.extend(h2(people, scenario))
        out.extend(h3(people, scenario))
    check(args.tables, out)
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / "S4_Eleke_sensitivity.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, out[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(out)
    print("Checked 9 reference rows; wrote all 27 results.")


if __name__ == "__main__":
    main()

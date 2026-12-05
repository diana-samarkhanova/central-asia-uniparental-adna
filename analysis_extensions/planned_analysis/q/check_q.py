"""Compare reported Y-Q subclades with terminal SNP names in the AADR annotation.

The classification used in the primary analysis is left untouched. Only an exact
match to an unambiguous AADR SNP can supply a more specific stem. No genotype
calls are made. The individual crosswalk is for local use only.
"""

import argparse
import csv
from collections import defaultdict
import io
import json
from math import isclose
from pathlib import Path
import re
import sys


def records(path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def terminal_labels(path):
    """Index published terminal mutations and ISOGG 12.03 labels from the same row."""
    labels = defaultdict(set)
    calls = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rd = csv.reader(stream, delimiter="\t")
        header = next(rd)
        if "terminal mutation" not in header[34] or "ISOGG" not in header[35] or "12.03" not in header[35]:
            raise ValueError("Expected AADR v66.p1 terminal mutation and ISOGG 12.03 fields")
        for row in rd:
            if row[34].startswith("Q-") and row[35].startswith("Q"):
                labels[row[34]].add(row[35])
                calls[row[0]] = (row[2], row[34], row[35])
    return labels, calls


def q_stem(labels, snps):
    """Return a stem only where all matched names agree at the chosen depth."""
    matched = [s for s in snps if s in labels]
    if snps and not matched:
        raise ValueError("No published Q marker matches the SNP dictionary")
    if any(len(labels[s]) != 1 for s in matched):
        raise ValueError("Ambiguous ISOGG annotation for a terminal SNP")
    mapped = [next(iter(labels[s])) for s in matched]
    stems = {m.group() if (m := re.match(r"^Q[0-9]+[a-z]", label)) else "Q" for label in mapped}
    if len(stems) > 1:
        raise ValueError("Reported terminal SNPs disagree at subclade depth")
    return matched, mapped, next(iter(stems), "")


def reconcile(aadr, people, files):
    labels, calls = terminal_labels(files["aadr"])
    papers = {}
    for key in ("damgaard", "gnecchi", "ghalichi", "berel"):
        for r in records(files[key], "\t"):
            if r["Y_Haplogroup"].startswith("Q"):
                uid = r["Poseidon_ID"].split(".")[0]
                if uid in papers:
                    raise ValueError("Duplicate published Y-Q annotation")
                papers[uid] = r["Y_Haplogroup"], files[key].name
    extra = {r["source_id"]: r for r in records(files["extra"] / "additional_marker_records.csv")}
    updates = {r["source_id"]: r for r in records(files["extra"] / "berel_published_updates.csv")}
    changes, rows = {}, []
    for person in people:
        uid = person["id"]
        in_q = person["y"] == "Q"
        if not in_q and uid not in papers:
            continue
        a = aadr.get(uid, {})
        reported = a.get("y_isogg_reported", "")
        paper, source = papers.get(uid, ("", ""))
        doi = a.get("publication_doi", "").removeprefix("https://doi.org/")
        if not in_q:
            status, snps = "unresolved in AADR, outside Q", []
        elif uid in updates or uid in extra:
            upd = updates.get(uid) or extra[uid]
            if paper and paper != upd["y_call"]:
                raise ValueError("Published Y label and cohort update disagree")
            paper, doi = upd["y_call"], upd["doi"]
            status = "recovered" if uid in updates else "additional"
            source = source or "Gill 2025, Data S1"
            snps = re.findall(r"Q-[A-Za-z]+[0-9]+", paper)
        else:
            status = "AADR"
            snps = [a["y_terminal_reported"]]
            if calls[a["y_call_genetic_id"]] != (uid, snps[0], reported):
                raise ValueError("AADR call and study catalogue disagree")
        matched, mapped, stem = q_stem(labels, snps)
        if stem and stem != "Q" and stem != person["ys"]:
            changes[uid] = stem
        rows.append(dict(individual_id=uid, country=person["country"], period=f"B{person['p']}",
                         status=status, publication_source=source, publication_label=paper,
                         aadr_label=reported, terminal_snps=", ".join(snps),
                         matched_snps=", ".join(matched), matched_labels=", ".join(mapped),
                         snp_stem=stem, original_stem=person["ys"], doi=doi))
    return rows, changes


def same(left, right):
    if str(left) == str(right):
        return True
    try:
        return isclose(float(left), float(right), rel_tol=0, abs_tol=1e-10)
    except (ValueError, TypeError):
        return False


def paired_effects(original, revised, social, draws, reference):
    """Retain changes to the early-dictionary comparison and all late-window rows."""
    def calculate(cohorts):
        early = [r for r in cohorts["AADR"] if r["country"] in social.NORTH and r["p"] <= 3]
        dictionary = {k: {r[k] for r in early if r[k] and (k.startswith("m") or r["sex"] == "M")}
                      for k in ("m", "y", "ms", "ys")}
        return social.paired(dictionary, cohorts, draws)

    rows = []
    for before, after, ref in zip(calculate(original), calculate(revised), records(reference), strict=True):
        if not all(same(before[k], ref[k]) for k in ref):
            raise ValueError("Unmodified paired analysis differs from the reference")
        if before["comparison"] != "not_seen_subclade":
            if before != after:
                raise ValueError("A Q subclade revision changed a macrogroup comparison")
            continue
        if before == after and before["window"] != "B4-8":
            continue
        row = {k: before[k] for k in ("cohort", "window", "paired_men", "sites", "mt_hits")}
        if any(after[k] != v for k, v in row.items()):
            raise ValueError("A Q subclade revision changed denominators or mitochondrial counts")
        for suffix, result in (("before", before), ("after", after)):
            row[f"y_hits_{suffix}"] = result["y_hits"]
            for k in ("delta", "ci_low", "ci_high"):
                row[f"{k}_{suffix}_pp"] = 100 * result[k] if result[k] != "" else ""
        rows.append(row)
    return rows


def restricted_effects(revised, joint, reference):
    """Compare changed subclade statistics in the shared-sample sensitivity analysis."""
    def subset(rows):
        return (r for r in rows if r["panel"] == "stem"
                and r["definition"] in ("not_seen_subclade", "stem_match"))

    rows = []
    old = subset(records(reference))
    new = subset(joint.joint_rows(revised, False))
    for before, after in zip(old, new, strict=True):
        keys = ("cohort", "kin", "window", "hypothesis", "definition", "paired_men", "sites", "cells")
        if not all(same(before[k], after[k]) for k in keys):
            raise ValueError("Eligibility changed after the Q subclade comparison")
        if all(same(before[k], after[k]) for k in before):
            continue
        row = {k: before[k] for k in keys}
        for k in ("estimate", "ci_low", "ci_high", "p_perm", "mt_hits", "y_hits", "y_within", "y_between"):
            row[f"{k}_before"] = before[k]
            row[f"{k}_after"] = after[k]
        rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    project = args.project.resolve()
    if args.out.resolve().is_relative_to(project):
        parser.error("Choose a private output directory outside the repository")
    sys.path[:0] = [str(project / "analysis_extensions/source_lineages"), str(project)]
    from analysis_extensions.planned_analysis.h3_expectation.h3_permutation_audit import load_inputs
    from analysis_extensions.planned_analysis.social import social
    from runtime import corrected_catalogue

    files = {k: args.data / v for k, v in json.loads(
        (args.data / "sources.json").read_text(encoding="utf-8-sig")).items()}
    cohorts, joint, _ = load_inputs(project, args.data)
    snapshot = project / "analysis_extensions/source_lineages/results/source_lineages.csv"
    catalogue = csv.DictReader(io.StringIO(corrected_catalogue(snapshot).decode("utf-8-sig")))
    rows, changes = reconcile({r["individual_id"]: r for r in catalogue}, cohorts["combined"], files)
    revised = {k: [dict(r, ys=changes.get(r["id"], r["ys"])) for r in people]
               for k, people in cohorts.items()}
    plan = project / "analysis_extensions/planned_analysis"
    args.out.mkdir(parents=True, exist_ok=True)
    social.save(args.out / "S5_Q_SNP_private.csv", rows)
    effects = paired_effects(cohorts, revised, social, joint.DRAW_COUNT, plan / "social/results/h2_paired.csv")
    social.save(args.out / "S5_Q_effects.csv", effects)
    shared = restricted_effects(revised, joint, plan / "joint/results/h2_h3_joint.csv")
    social.save(args.out / "S5_Q_joint_stem.csv", shared)
    print(f"Q subclade comparison: {len(changes)} revised stems, {len(effects)} paired rows, "
          f"{len(shared)} changed shared-sample rows.")


if __name__ == "__main__":
    main()

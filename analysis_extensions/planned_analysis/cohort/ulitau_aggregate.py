"""Combine additive marker counts and reproduce the publication-correction table."""
import argparse
import csv
from collections import Counter
from pathlib import Path

FIELDS=("n","mt_calls","mt8","y_calls","y_R1a_R1b","paired","paired_mt8","paired_y5","paired_y4")
SCENARIOS={
    "AADR":("baseline",),
    "AADR_calls_corrected":("corrected",),
    "65_previously_reviewed":("new_unflagged","new_possible_overlap"),
    "Ulitau_only":("ulitau",),
    "expanded_65":("corrected","new_unflagged","new_possible_overlap"),
    "AADR_plus_Ulitau":("baseline","ulitau"),
    "expanded_65_plus_Ulitau":("corrected","new_unflagged","new_possible_overlap","ulitau"),
    "expanded_conservative_plus_Ulitau":("corrected","new_unflagged","ulitau"),
}
PERIODS={"B8":("B8",),"B4-8":("B4-7","B8"),"B1-8":("B1-3","B4-7","B8")}


def summarize(data):
    expected={(c,p) for s in SCENARIOS.values() for c in s for p in PERIODS["B1-8"]}
    cells={}
    for row in data:
        key=(row["component"],row["period"])
        if key in cells:
            raise ValueError("Repeated aggregate component")
        counts={k:int(row[k]) for k in FIELDS}
        if min(counts.values()) < 0 or not (
                counts["paired_y4"]<=counts["paired_y5"]<=counts["paired"]<=counts["y_calls"]<=counts["n"]
                and counts["paired_mt8"]<=counts["paired"]<=counts["mt_calls"]<=counts["n"]
                and counts["mt8"]<=counts["mt_calls"] and counts["y_R1a_R1b"]<=counts["y_calls"]):
            raise ValueError("Inconsistent denominators")
        cells[key]=counts
    if set(cells)!=expected:
        raise ValueError("Missing or unexpected component and period")
    for name,components in SCENARIOS.items():
        for period,blocks in PERIODS.items():
            totals=Counter()
            for component in components:
                for block in blocks:
                    totals.update(cells[component,block])
            row=dict(scenario=name,region="KZ_KG",period=period,**{k:totals[k] for k in FIELDS})
            for label in ("5","4"):
                row["delta"+label]=((row["paired_y"+label]-row["paired_mt8"])/row["paired"] if row["paired"] else "")
            yield row


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    args=p.parse_args()
    with args.counts.open(encoding="utf-8-sig",newline="") as stream:
        rows=list(summarize(csv.DictReader(stream)))
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with args.out.open("w",encoding="utf-8",newline="") as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

"""Separate one-site addition sensitivity with published Gill et al. Bronze Age data."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
from pathlib import Path
import re
import zipfile

from build import SOURCE_SHA, checked_bytes, mt_levels, read_rows, y_levels, write_rows
from additional_studies_audit import SUPP_NAME, SUPP_SHA, rows

HERE=Path(__file__).resolve().parent
BIN="B3 1800-901 BCE"


def alias_clearance(annotation):
    all_rows=read_rows(checked_bytes(annotation,SOURCE_SHA),delimiter="\t")
    gid=next(iter(all_rows[0]))
    cols=[gid,"Individual ID","Skeletal code","Locality","Group ID","Publication abbreviation"]
    # Includes all published KKN sample aliases, KKBR excavation numbers, and
    # KKOP specimen identifiers in the primary article's sample-provenance text.
    words=re.compile(r"\b(?:KKN[\s._-]*\d+|KKBR[\s._-]*\d+|KKOP[\s._-]*\d+)|koken|köken|kokentau",re.I)
    hits=[r[gid] for r in all_rows if any(words.search(r.get(k,"")) for k in cols)]
    if hits:
        raise ValueError("Review site/collection/source identity overlap before assigning an additional site")
    return len(all_rows)


def aggregate_ledger(package):
    import openpyxl
    with zipfile.ZipFile(package) as z:
        b=z.read(SUPP_NAME)
    if hashlib.sha256(b).hexdigest()!=SUPP_SHA:
        raise ValueError("Unexpected archived ledger")
    w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    r=[r for r in rows(w["Post-freeze"]) if r["publication_key"]=="Gill2025_Koken"]
    if len(r)!=21 or len({x["sample_id"] for x in r})!=21:
        raise ValueError("Unexpected Gill archive")
    if {x["sample_id"] for x in r if int(x["date_end_year"])< -3500}!={"KKN001","KKN002"}:
        raise ValueError("Early Neolithic exclusions changed")
    if sum("KKN089" in str(x["sample_aliases"]) and "KKN091" in str(x["sample_aliases"]) for x in r)!=1:
        raise ValueError("Missing merged-person record")
    counts=Counter()
    for x in r:
        lo,hi=sorted([int(x["date_start_year"]),int(x["date_end_year"])])
        if not -1800 <= (lo+hi)/2 <= -901:
            continue
        for scenario in ["midpoint", "interval_within_B3"]:
            if scenario=="interval_within_B3" and not (-1800<=lo<=hi<=-901):
                continue
            mt=mt_levels(x["mt_haplogroup"])[0]
            y=x["y_haplogroup"] or ""
            y_call=y.split(" (",1)[0]
            macro=y_levels(y_call,y_call)[0]
            counts[scenario,"mtDNA",mt]+=1
            if macro:
                counts[scenario,"Y",macro]+=1
    if sum(v for (s,m,k),v in counts.items() if s=="midpoint" and m=="mtDNA")!=19:
        raise ValueError("Unexpected Bronze Age sample size")
    return [{"scenario":s,"analysis_bin":BIN,"country":"Kazakhstan","site":"Koken","marker":m,
             "macro":k,"calls":v} for (s,m,k),v in sorted(counts.items())]


def compare(source,aggregate):
    result=[]
    for marker,field in [("mtDNA","mt_macro"),("Y","y_macro")]:
        sites=defaultdict(Counter)
        for row in source:
            if row["analysis_bin"]==BIN and row[field]:
                sites[row["site_key"]][row[field]]+=1
        for scenario in sorted({a["scenario"] for a in aggregate}):
            added={a["macro"]:int(a["calls"]) for a in aggregate if a["marker"]==marker and a["scenario"]==scenario}
            total=sum(added.values())
            cats=sorted(set(added).union(*(v.keys() for v in sites.values())))
            n=len(sites)
            old={c:sum(s[c]/sum(s.values()) for s in sites.values())/n for c in cats}
            new=({c:(n*old[c]+added.get(c,0)/total)/(n+1) for c in cats} if total else old.copy())
            tv=sum(abs(old[c]-new[c]) for c in cats)/2
            for c in cats:
                result.append({"scenario":scenario,"analysis_bin":BIN,"marker":marker,"macro":c,
                 "n_calls_frozen":sum(sum(s.values()) for s in sites.values()),"added_calls":total,
                 "n_sites_frozen":n,"n_sites_expanded":n+int(total>0),"frozen_share":f"{old[c]:.9f}",
                 "expanded_share":f"{new[c]:.9f}","change_pp":f"{100*(new[c]-old[c]):.6f}",
                 "tv_from_frozen":f"{tv:.9f}"})
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=HERE/"results/source_lineages.csv")
    p.add_argument("--aggregate",type=Path,default=HERE/"results/koken_macro_counts.csv")
    p.add_argument("--historical-package",type=Path)
    p.add_argument("--aadr",type=Path)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.historical_package and not a.aadr:
        p.error("Rebuilding the aggregate also requires --aadr for the alias/site screen")
    if a.aadr:
        print(f"AADR rows with collection-code, sample, site and reference screening: {alias_clearance(a.aadr)}")
    if a.historical_package:
        aggregate=aggregate_ledger(a.historical_package)
        write_rows(a.aggregate,aggregate)
    else:
        aggregate=read_rows(a.aggregate.read_bytes())
    result=compare(read_rows(a.source.read_bytes()),aggregate)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    write_rows(a.out,result)
